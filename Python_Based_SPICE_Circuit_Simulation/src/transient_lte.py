"""Variable-step BDF2 transient driver with local-truncation-error (LTE) control.

Reuses step_euler() as the per-step Newton solver (its capacitor/inductor
companion models take integration coefficients), and adds what the original
fixed-step Backward-Euler loop lacked:

* 2nd-order variable-step BDF2 (L-stable: no trapezoidal ringing on edges),
  falling back to Backward Euler on the first step and after source breakpoints;
* step size chosen from an LTE estimate (Milne's device: corrector vs. predictor);
* time points forced onto source breakpoints (PULSE/PWL corners) and onto the
  output grid, so the output is the actual solution at k*tstep, not a sample of
  whatever step happened to cross it;
* real rollback of all state on a rejected step (the old loop aliased its
  "saved" copies, so a rejected step could not be undone);
* fresh copies of the base matrix/vector per step (step_euler stamps DC
  voltage sources into them in place, which used to accumulate every step).
"""
import copy

import numpy as np

from transientfunc_0201 import step_euler

RELTOL = 1e-3  # relative LTE tolerance (same default as SPICE)
TRTOL = 7.0    # SPICE's LTE overestimation factor
CHGTOL = 1e-14 # SPICE's absolute charge/flux tolerance [C] / [Wb]
# LTE is checked on capacitor charge q = C*v and inductor flux phi = L*i, against
# TRTOL * (RELTOL*|q| + CHGTOL), exactly as SPICE does. For tiny parasitic caps the
# CHGTOL floor dominates, so they do not force tiny steps.
NEWTON_FAIL = 101  # step_euler reports this iteration count when Newton did not converge


def bdf2_coeffs(h, h_prev):
    """Variable-step BDF2: x' ~= (a0*x_{n+1} - a1*x_n + a2*x_{n-1}) / h."""
    w = h / h_prev
    return ((1 + 2 * w) / (1 + w), 1 + w, w * w / (1 + w))


BE_COEFFS = (1.0, 1.0, 0.0)

# diagnostics, reset per run
STATS = {}


def source_breakpoints(components, typelist, end_time):
    """Times where a source waveform has a corner (PULSE edges, PWL points)."""
    bps = set()
    for c, typ in zip(components, typelist):
        if typ not in ("V", "I"):
            continue
        sin = getattr(c, "sin", [0.0] * 6)
        if sin[1] != 0:  # step_euler checks sin before pulse/pwl
            if 0 < sin[3] <= end_time:
                bps.add(sin[3])  # SIN switches on at TD
            continue
        pulse = getattr(c, "pulse", None)
        if pulse is not None and pulse[6] != 0:
            _v1, _v2, td, tr, tf, pw, per = pulse[:7]
            k = 0
            while td + k * per <= end_time and k < 1_000_000:
                base = td + k * per
                for off in (0.0, tr, tr + pw, tr + pw + tf):
                    if 0 < base + off <= end_time:
                        bps.add(base + off)
                k += 1
        elif getattr(c, "pwl", None):
            for tp, _v in c.pwl:
                if 0 < tp <= end_time:
                    bps.add(tp)
    return bps


def _shift_history(X, checknode, check_current, dic_node, C_pass, L_pass):
    """Same bookkeeping as the original loop: [older, newer] per C and L."""
    for i, (str1, str2) in enumerate(checknode):
        p1, p2 = dic_node[str1], dic_node[str2]
        if str1 == "0":
            v = -X[p2 - 1]
        elif str2 == "0":
            v = X[p1 - 1]
        else:
            v = X[p1 - 1] - X[p2 - 1]
        C_pass[i][0] = C_pass[i][-1]
        C_pass[i][1] = v
    for i, row in enumerate(check_current):
        L_pass[i][0] = L_pass[i][-1]
        L_pass[i][1] = X[row]


def _reactive_state(X, checknode, check_current, dic_node, scale):
    """Charge of each capacitor and flux of each inductor (scale = C or L values).

    LTE is measured only on charge-storage elements, as SPICE does: purely
    algebraic nodes jump at logic edges and say nothing about integration error.
    """
    vals = []
    for str1, str2 in checknode:
        p1, p2 = dic_node[str1], dic_node[str2]
        v1 = 0.0 if str1 == "0" else X[p1 - 1]
        v2 = 0.0 if str2 == "0" else X[p2 - 1]
        vals.append(v1 - v2)
    for row in check_current:
        vals.append(X[row])
    return np.array(vals, dtype=float) * scale


def _predict(hist, t):
    """Polynomial extrapolation through the last (up to 3) accepted points."""
    pts = hist[-3:]
    if len(pts) == 1:
        return pts[0][1]
    out = 0.0
    for j, (tj, Xj) in enumerate(pts):  # Lagrange form
        w = 1.0
        for m, (tm, _) in enumerate(pts):
            if m != j:
                w *= (t - tm) / (tj - tm)
        out = out + w * Xj
    return out


def run_bdf2(*, L_pass, element1, nonlin_his, matrixA, vectorB, nodelist, C_pass,
             dic_node, matrix_size, typelist, dic_component, tv_namelist, tv_nodelist,
             element2, components, nonlin_namelist, nonlin_nodelist, mos_device_list,
             mos_device_node, vgs_his, vds_his, increment, end_time):
    """Return (x, result): output times k*increment (and end_time) and solutions."""
    STATS.clear(); STATS.update(steps=0, newton_iters=0, newton_rejects=0, lte_rejects=0)
    tstep = increment
    hmin = tstep * 1e-9
    eps = tstep * 1e-9

    def solve(t, h, coeffs, state):
        C, L, nl, vgs, vds = state
        return step_euler(L, element1, nl, matrixA.copy(), vectorB.copy(), nodelist, C,
                          dic_node, matrix_size, typelist, dic_component, tv_namelist,
                          tv_nodelist, element2, components, t, h, nonlin_namelist,
                          nonlin_nodelist, mos_device_list, mos_device_node, vgs, vds,
                          coeffs=coeffs)

    state = [C_pass, L_pass, nonlin_his, vgs_his, vds_his]

    # t = 0: same as the original loop (one BE step of size tstep, sources at t=0),
    # which turns the initial capacitor/inductor state into the t=0 solution.
    X, check_current, checknode, state[2], state[3], state[4], _ = solve(0.0, tstep, None, state)
    _shift_history(X, checknode, check_current, dic_node, state[0], state[1])

    n_out = int(np.floor(end_time / tstep + 1e-9))
    grid = [k * tstep for k in range(n_out + 1)]
    if end_time - grid[-1] > eps:
        grid.append(end_time)
    src_bps = source_breakpoints(components, typelist, end_time)
    stops = sorted(set(grid[1:]) | src_bps)

    x, result = [0.0], [np.array(X, dtype=float)]
    # C values in checknode order, then L values in check_current order (both follow tv_namelist)
    scale = np.array(
        [components[dic_component[n]].value for n in tv_namelist if typelist[dic_component[n]] == "C"]
        + [components[dic_component[n]].value for n in tv_namelist if typelist[dic_component[n]] == "L"],
        dtype=float)
    hist = [(0.0, _reactive_state(np.asarray(X, dtype=float), checknode, check_current, dic_node, scale))]
    t, h, h_prev = 0.0, tstep * 0.1, None
    order = 1
    stop_i, out_i = 0, 1
    n_reject = 0

    while t < end_time - eps:
        while stops[stop_i] <= t + eps:
            stop_i += 1
        remaining = stops[stop_i] - t
        h = min(h, tstep)
        if remaining <= h * 1.0001:
            h = remaining
        elif remaining < 2 * h:
            h = remaining / 2  # avoid a sliver step right before the stop

        use_bdf2 = order == 2 and h_prev is not None
        coeffs = bdf2_coeffs(h, h_prev) if use_bdf2 else BE_COEFFS
        saved = copy.deepcopy(state)
        X, check_current, checknode, state[2], state[3], state[4], iti = solve(t + h, h, coeffs, state)

        STATS["steps"] += 1
        STATS["newton_iters"] += iti
        if iti >= NEWTON_FAIL and h > hmin:
            STATS["newton_rejects"] += 1
            state = saved
            h /= 8
            n_reject += 1
            continue

        X = np.asarray(X, dtype=float)
        S = _reactive_state(X, checknode, check_current, dic_node, scale)
        ratio = 0.0
        if len(hist) >= 2 and S.size:
            Sp = _predict(hist, t + h)
            # Milne's device: LTE ~ C_corr / (C_pred - C_corr) * (S - Sp)
            k = 2 / 11 if (use_bdf2 and len(hist) >= 3) else 1 / 3
            sn = hist[-1][1]
            tol = TRTOL * (RELTOL * np.maximum(np.abs(S), np.abs(sn)) + CHGTOL)
            ratio = float(np.max(k * np.abs(S - Sp) / tol))
            if ratio > 1 and h > hmin * 10:
                STATS["lte_rejects"] += 1
                state = saved
                p = 3 if use_bdf2 else 2
                h *= max(0.1, 0.9 * ratio ** (-1 / p))
                n_reject += 1
                continue

        # accept
        t = t + h
        if abs(t - stops[stop_i]) <= eps:
            t = stops[stop_i]
        _shift_history(X, checknode, check_current, dic_node, state[0], state[1])
        hist.append((t, S))
        if len(hist) > 3:
            hist.pop(0)
        h_prev = h

        while out_i < len(grid) and grid[out_i] <= t + eps:
            if abs(grid[out_i] - t) <= eps:
                x.append(grid[out_i])
                result.append(X)
            out_i += 1

        if any(abs(t - b) <= eps for b in (stops[stop_i],)) and t in src_bps:
            # waveform corner: restart at first order with a small step
            order = 1
            hist = hist[-1:]
            h = min(h, tstep * 0.1)
        else:
            order = 2
            p = 3 if use_bdf2 else 2
            grow = 2.0 if ratio == 0 else min(2.0, 0.9 * ratio ** (-1 / p))
            h = h * max(grow, 0.5)

    return x, result
