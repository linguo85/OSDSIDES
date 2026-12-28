"""
C+
C***********************************************************************
C
C Subroutine CONACC
C
C Purpose: Constraint accumulation for nonlinear/adapted constraints.
C
C***********************************************************************
C-
"""

from alplim import MAXACC, MDESV


def DELACC(NDESV, NACCUM, NACCIT, NACCON, DGACC, RHSACC):
    """
    Fortran DELACC:
    remove the oldest iteration-batch from accumulated constraints.
    """
    ndel = 1
    while (ndel + 1 <= MAXACC) and (NACCIT[ndel + 1] == NACCIT[1]):
        ndel += 1

    for i in range(ndel + 1, MAXACC + 1):
        for j in range(1, NDESV + 1):
            DGACC[i - ndel][j] = DGACC[i][j]
        RHSACC[i - ndel] = RHSACC[i]
        NACCIT[i - ndel] = NACCIT[i]
        NACCON[i - ndel] = NACCON[i]

    NACCUM -= ndel
    if NACCUM < 0:
        NACCUM = 0
    return NACCUM, NACCIT, NACCON, DGACC, RHSACC


def CONACC(
    INUMSY, NACCUM, NDESV, NNLINQ, NNUCON,
    IADCON, NACCIT, NACCON, NEWCON,
    CONVEX, DG, DGNEW, RHS, RHSNEW,
    LADAP,
    DGACC, RHSACC,
):
    # Accumulate convex admissible nonlinear inequality constraints.
    if NNLINQ > 0:
        for nc in range(1, NNLINQ + 1):
            if IADCON[nc] > 0:
                if CONVEX[nc] < -0.15:
                    NACCUM += 1
                    if NACCUM > MAXACC:
                        NACCUM, NACCIT, NACCON, DGACC, RHSACC = DELACC(
                            NDESV, NACCUM, NACCIT, NACCON, DGACC, RHSACC
                        )

                    for j in range(1, NDESV + 1):
                        DGACC[NACCUM][j] = DG[nc][j]
                    RHSACC[NACCUM] = RHS[nc]
                    NACCIT[NACCUM] = INUMSY
                    NACCON[NACCUM] = nc

    # Accumulate all NEW adapted constraints when adaptation is enabled.
    if LADAP and (NNUCON > 0):
        for nc in range(1, NNUCON + 1):
            NACCUM += 1
            if NACCUM > MAXACC:
                NACCUM, NACCIT, NACCON, DGACC, RHSACC = DELACC(
                    NDESV, NACCUM, NACCIT, NACCON, DGACC, RHSACC
                )

            src = NEWCON[nc]
            for j in range(1, NDESV + 1):
                DGACC[NACCUM][j] = DGNEW[src][j]
            RHSACC[NACCUM] = RHSNEW[src]
            NACCIT[NACCUM] = INUMSY
            NACCON[NACCUM] = src

    return NACCUM, NACCIT, NACCON, DGACC, RHSACC

