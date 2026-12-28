"""
C+
C***********************************************************************
C
C Subroutine DERIV
C
C Purpose: Compute first/second derivative approximations for constraints/goals.
C
C***********************************************************************
C-
"""
from conlin import CONLIN
from conchk import CONCHK


def DERIV(
    NUOUT, NDESV, NNLCON, NNLGOA, NVSEL, IACTVR,
    DESVAR, GVAL, PESTEP, VBOUNS,
    IADCON, KON1, MODIF,
    CONVEX, DG, DGTNGT, D2GDX2, RHS,
    GCALC,
):
    if (NNLCON + NNLGOA) <= 0:
        return KON1, IADCON, MODIF, CONVEX, DG, DGTNGT, D2GDX2, RHS

    DG, DGTNGT, D2GDX2 = CONLIN(
        NUOUT, NDESV, NNLCON, NNLGOA, NVSEL,
        IACTVR, IADCON,
        DESVAR, VBOUNS, PESTEP, GVAL,
        DG, DGTNGT, D2GDX2,
        GCALC,
    )

    # For each nonlinear constraint call CONCHK and identify suppressions.
    # Goals are not suppressed.
    JADC = 0

    for NC in range(1, NNLCON + NNLGOA + 1):
        if IADCON[NC] != 0 or NC > NNLCON:
            # Form right hand side for linearized constraint.
            SUMRHS = 0.0
            for J in range(1, NDESV + 1):
                SUMRHS += DESVAR[J] * DG[NC][J]
            RHS[NC] = SUMRHS - GVAL[NC]

            IADCNC = IADCON[NC]
            IADCNC, MODIF = CONCHK(
                NC, NDESV, NNLCON, IACTVR,
                DG, GVAL, SUMRHS, VBOUNS,
                IADCNC, MODIF
            )

            # Adjust IADCON(NC)
            #   0     if suppressed by user
            #   JADC  if admissible
            #   -NC   if suppressed by program
            if IADCON[NC] != IADCNC:
                KON1 += 1
                if IADCNC > 0:
                    JADC += 1
                    IADCON[NC] = JADC
                else:
                    IADCON[NC] = IADCNC

            # Calculate convexity for current constraint/goal function.
            SCONVX = 0.0
            JJ = 0
            for IRV in range(1, NDESV + 1):
                if IACTVR[IRV] > 0:
                    SCAL2 = VBOUNS[1][IRV] ** 2.0
                    SCONVX += D2GDX2[NC][IRV] * SCAL2
                    JJ += 1
            CONVEX[NC] = (SCONVX / JJ) if JJ > 0 else 0.0

    return KON1, IADCON, MODIF, CONVEX, DG, DGTNGT, D2GDX2, RHS



