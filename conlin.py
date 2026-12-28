"""
C+
C***********************************************************************
C
C Subroutine CONLIN
C
C Purpose: Build linearized coefficients/RHS for nonlinear terms.
C
C***********************************************************************
C-
"""
from coeff2 import COEFF2

TINY = 1.0e-12
THDIFF = 1.0e-6

def _normalize_gcalc_result(vals, n):
    if len(vals) == n + 1:
        return vals
    out = [0.0] * (n + 1)
    for i in range(1, n + 1):
        out[i] = vals[i - 1]
    return out


def CONLIN(
    NUOUT, NDESV, NNLCON, NNLGOA, NVSEL,
    IACTVR, IADCON,
    DESVAR, VBOUNS, PESTEP, GVAL,
    DG, DGTNGT, D2GDX2,
    GCALC,
    *,
    tiny=TINY,
    thdiff=THDIFF,
    write_fn=None,
):
    total_ng = NNLCON + NNLGOA
    GM = [[0.0] * 3 for _ in range(total_ng + 1)]
    GMINLC = [0.0] * (total_ng + 1)

    def w(msg):
        if write_fn is not None:
            write_fn(NUOUT, msg)

    # Perturb variable values systematically and track response in g-values.
    for IDV in range(1, NDESV + 1):
        LNEG = False

        if IACTVR[IDV] > 0:
            # Selection variables (boolean) cannot use second-order fit.
            if IDV > (NDESV - NVSEL):
                L2ORDR = False
            else:
                L2ORDR = True

            # Enforce minimum perturbation size.
            DIFF = PESTEP[IDV]
            if DIFF < thdiff:
                DIFF = thdiff
            DIFF2 = DIFF * DIFF

            # First perturbation always evaluated; second only if 2nd-order.
            for IPERTB in range(1, 3):
                if (IPERTB == 1) or ((IPERTB == 2) and L2ORDR):
                    if IPERTB == 1:
                        SIGN = -1.0
                    elif not LNEG:
                        SIGN = 1.0
                    else:
                        SIGN = 2.0

                    DSTORE = DESVAR[IDV]
                    DESVAR[IDV] = DESVAR[IDV] + SIGN * DIFF

                    # Special case: if negative value occurs, switch to
                    # two positive perturbations (Fortran LNEG path).
                    if DESVAR[IDV] < 0.0:
                        LNEG = True
                        DESVAR[IDV] = DSTORE + DIFF

                    # Bounds are not clipped; warning is emitted like Fortran.
                    if DESVAR[IDV] < VBOUNS[1][IDV]:
                        w(
                            " *** WARNING *** \n"
                            f"  In the calculation of the gradients the lower bound of variable no. {IDV:3d}\n"
                            f"  had to be violated for the perturbation.  Violating value: {DESVAR[IDV]:12.5g}\n"
                        )
                    elif DESVAR[IDV] > VBOUNS[2][IDV]:
                        w(
                            " *** WARNING *** \n"
                            f"  In the calculation of the gradients the upper bound of variable no. {IDV:3d}\n"
                            f"  had to be violated for the perturbation.  Violating value: {DESVAR[IDV]:12.5g}\n"
                        )

                    vals = GCALC(1, NDESV, NNLCON, NNLGOA, NUOUT, DESVAR)
                    GMINLC = _normalize_gcalc_result(vals, total_ng)
                    for NC in range(1, total_ng + 1):
                        GM[NC][IPERTB] = GMINLC[NC]

                    DESVAR[IDV] = DSTORE
        else:
            L2ORDR = False
            DIFF = PESTEP[IDV] if IDV < len(PESTEP) else thdiff
            if DIFF < thdiff:
                DIFF = thdiff
            DIFF2 = DIFF * DIFF

        for NC in range(1, total_ng + 1):
            if (IADCON[NC] != 0) or (NC > NNLCON):
                if IACTVR[IDV] > 0:
                    if L2ORDR:
                        # Second-order gradient path.
                        if not LNEG:
                            DGTNGT[NC][IDV] = (GM[NC][2] - GM[NC][1]) / (2.0 * DIFF)
                            DG2 = (GM[NC][1] + GM[NC][2] - 2.0 * GVAL[NC]) / DIFF2
                        else:
                            DGTNGT[NC][IDV] = (GM[NC][2] - GVAL[NC]) / (2.0 * DIFF)
                            DG2 = (GVAL[NC] + GM[NC][2] - 2.0 * GM[NC][1]) / DIFF2

                        # Use COEFF2 for improved first-order coefficient.
                        if not LNEG:
                            DG[NC][IDV] = COEFF2(GVAL[NC], DGTNGT[NC][IDV], DG2, tiny)
                        else:
                            DG[NC][IDV] = COEFF2(GM[NC][1], DGTNGT[NC][IDV], DG2, tiny)

                        D2GDX2[NC][IDV] = DG2
                    else:
                        if not LNEG:
                            DGTNGT[NC][IDV] = (GVAL[NC] - GM[NC][1]) / DIFF
                        else:
                            DGTNGT[NC][IDV] = (GM[NC][1] - GVAL[NC]) / DIFF

                        DG[NC][IDV] = DGTNGT[NC][IDV]
                        D2GDX2[NC][IDV] = 0.0
                else:
                    DGTNGT[NC][IDV] = 0.0
                    DG[NC][IDV] = 0.0
                    D2GDX2[NC][IDV] = 0.0
            else:
                DGTNGT[NC][IDV] = 0.0
                DG[NC][IDV] = 0.0
                D2GDX2[NC][IDV] = 0.0

    return DG, DGTNGT, D2GDX2


