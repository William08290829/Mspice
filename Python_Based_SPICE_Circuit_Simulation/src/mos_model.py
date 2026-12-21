"""Shared MOSFET model: one place for the equations that used to be copied
14 times across step_euler, BDF2, Dc_bias, Dc_analysis and ac_analysis.

The device is linearised around (Vgs, Vds) as a Norton companion

    Id ~= a11*Vgs + a12*Vds + b1      a11 = gm, a12 = gds, b1 = Id - gm*Vgs - gds*Vds

which is what the MNA stamps in those functions consume. For PMOS the callers
pass |Vgs|, |Vds| style voltages (as before) and polarity=-1, which negates b1.

Channel-length modulation (lambda = 1/VA), selected with MSPICE_LAMBDA_MODEL:

  "senior_project" (the original Mspice equations from the senior project)
      triode: Id = k'(Vov*Vds - Vds^2/2)
      sat:    Id = k'/2 * Vov^2 * (1 + lambda*(Vds - Vov))
      Id is continuous at Vds = Vov, gds is not (0 in triode, lambda*Id in sat).

  "spice"  (default; SPICE Level 1, what ngspice uses for level=1)
      triode: Id = k'(Vov*Vds - Vds^2/2) * (1 + lambda*Vds)
      sat:    Id = k'/2 * Vov^2 * (1 + lambda*Vds)
      Id and gds are both continuous at Vds = Vov. For Vds < 0 drain and
      source are swapped, as in SPICE (the lambda term is not valid there).

with k' = k*W/L and Vov = Vgs - Vt. Below Vt there is a tiny exponential
sub-threshold current (Is = exp(-32.236) ~ 1e-14 A, VT = 25.85 mV): "senior_project"
keeps the original Vds-independent term, "spice" uses Isub*(1 - exp(-Vds/VT)), which is
zero at Vds = 0 (needed once drain and source can swap).
"""
import os

from utils import fast_exp

LAMBDA_MODEL = os.environ.get("MSPICE_LAMBDA_MODEL", "spice")
if LAMBDA_MODEL not in ("senior_project", "spice"):
    raise ValueError(f"MSPICE_LAMBDA_MODEL must be 'senior_project' or 'spice', got {LAMBDA_MODEL!r}")

_VT_THERMAL = 0.0258528413
_LN_IS = 32.2361913  # -ln(Is)


def mos_linearize(Vgs, Vds, W_L, k, va, Vt, polarity=1, cutoff_le=False, triode_ge=False):
    """Return (a11, a12, b1) = (gm, gds, Id - gm*Vgs - gds*Vds), b1 negated for polarity=-1.

    cutoff_le / triode_ge reproduce the region boundaries each original copy used
    (Vgs <= Vt vs Vgs < Vt, Vov >= Vds vs Vov > Vds). Id is continuous across them,
    so they only matter when a voltage lands exactly on a boundary; they are kept
    so the default model is bit-for-bit identical to the code it replaced.
    """
    if LAMBDA_MODEL == "spice":
        return _spice_level1(Vgs, Vds, W_L, k, va, Vt, polarity, cutoff_le, triode_ge)

    # Cutoff (sub-threshold exponential)
    if (Vgs <= Vt) if cutoff_le else (Vgs < Vt):
        a12 = 0
        a11 = fast_exp((Vgs - Vt) / _VT_THERMAL - _LN_IS) / _VT_THERMAL
        b1 = a11 * _VT_THERMAL - a11 * (Vgs)
        return a11, a12, (b1 if polarity > 0 else -b1)

    in_triode = ((Vgs - Vt) >= Vds) if triode_ge else ((Vgs - Vt) > Vds)

    # original Mspice equations, kept verbatim
    if in_triode:
        a11 = W_L * k * Vds
        a12 = W_L * k * ((Vgs - Vt) - Vds)
        b1 = (
            W_L * k * ((Vgs - Vt) * Vds - (Vds) ** 2 / 2)
            - a11 * Vgs
            - a12 * Vds
        )
    else:
        a11 = (
            (1 / 2)
            * W_L
            * k
            * (
                2 * (Vgs - Vt) * (1 + 1 / va * (Vds - (Vgs - Vt)))
                - 1 / va * (Vgs - Vt) ** 2
            )
        )
        a12 = (1 / 2) * W_L * k * 1 / va * (Vgs - Vt) ** 2
        b1 = (
            (1 / 2)
            * W_L
            * k
            * (Vgs - Vt) ** 2
            * (1 + 1 / va * (Vds - (Vgs - Vt)))
            - a11 * Vgs
            - a12 * Vds
        )

    return a11, a12, (b1 if polarity > 0 else -b1)


def _spice_level1(Vgs, Vds, W_L, k, va, Vt, polarity, cutoff_le, triode_ge):
    """SPICE Level 1 with reverse-mode handling.

    (1 + lambda*Vds) is only meaningful for Vds >= 0 (it reaches zero at
    Vds = -1/lambda), so like SPICE we swap drain and source when Vds < 0:
        Id(Vgs, Vds) = -Id_fwd(Vgd, -Vds),  Vgd = Vgs - Vds
    which by the chain rule gives gm = -gm_fwd and gds = gm_fwd + gds_fwd.
    """
    if Vds < 0:
        gm_f, gds_f, b1_f = _spice_level1(Vgs - Vds, -Vds, W_L, k, va, Vt, 1, cutoff_le, triode_ge)
        Id = -(gm_f * (Vgs - Vds) + gds_f * (-Vds) + b1_f)
        a11 = -gm_f
        a12 = gm_f + gds_f
        b1 = Id - a11 * Vgs - a12 * Vds
        return a11, a12, (b1 if polarity > 0 else -b1)

    if (Vgs <= Vt) if cutoff_le else (Vgs < Vt):
        # Sub-threshold: Isub*(1 - exp(-Vds/VT)). The original term ignored Vds, so an
        # off device carried Isub even at Vds = 0; with the drain/source swap that
        # becomes a +-Isub jump at Vds = 0 and Newton chatters on stacked devices.
        isub = fast_exp((Vgs - Vt) / _VT_THERMAL - _LN_IS)
        e = fast_exp(-Vds / _VT_THERMAL)
        Id = isub * (1 - e)
        a11 = Id / _VT_THERMAL
        a12 = isub * e / _VT_THERMAL
        b1 = Id - a11 * Vgs - a12 * Vds
        return a11, a12, (b1 if polarity > 0 else -b1)

    lam = 1 / va
    Vov = Vgs - Vt
    kp = W_L * k
    clm = 1 + lam * Vds
    in_triode = (Vov >= Vds) if triode_ge else (Vov > Vds)
    if in_triode:
        Id0 = kp * (Vov * Vds - Vds ** 2 / 2)
        Id = Id0 * clm
        a11 = kp * Vds * clm
        a12 = kp * (Vov - Vds) * clm + Id0 * lam
    else:
        Id = 0.5 * kp * Vov ** 2 * clm
        a11 = kp * Vov * clm
        a12 = 0.5 * kp * Vov ** 2 * lam
    b1 = Id - a11 * Vgs - a12 * Vds
    return a11, a12, (b1 if polarity > 0 else -b1)
