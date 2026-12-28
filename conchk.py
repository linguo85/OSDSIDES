"""
C+
C***********************************************************************
C
C Subroutine CONCHK
C
C Purpose: Check convexity/admissibility flags for nonlinear constraints.
C
C***********************************************************************
C-
"""
TINY = 1.0e-12

def CONCHK(NC, NDESV, NNLCON, IACTVR, DG, GVAL, SUMRHS, VBOUNS, IADCNC, MODIF, tiny=TINY):
    # 1.0 Initialize local variables.
    ICONC = 0
    JPICK = 0

    # 2.0 If all coefficients are zero, set ICONC = 1;
    # otherwise identify one non-zero coefficient.
    for J in range(1, NDESV + 1):
        if abs(DG[NC][J]) > tiny:
            JPICK = J
            break
    else:
        ICONC = 1

    # 3.0 If nonlinear constraint value is negative, test suppression logic.
    if (NC <= NNLCON) and (GVAL[NC] < 0.0) and (ICONC == 0):
        # 4.1 If any active coefficient has opposite sign, do not suppress.
        for J in range(1, NDESV + 1):
            if IACTVR[J] > 0:
                if DG[NC][JPICK] * DG[NC][J] < 0.0:
                    break
        else:
            # 4.2 All coefficients have same sign:
            # test if root can exist inside variable bounds.
            if DG[NC][JPICK] <= 0.0:
                RHSLC = 0.0
                for J in range(1, NDESV + 1):
                    RHSLC += VBOUNS[1][J] * DG[NC][J]
                if (RHSLC - SUMRHS) < abs(GVAL[NC]):
                    ICONC = 2
            else:
                RHSLC = 0.0
                for J in range(1, NDESV + 1):
                    RHSLC += VBOUNS[2][J] * DG[NC][J]
                if (RHSLC - SUMRHS) < abs(GVAL[NC]):
                    ICONC = 3

    # 5.0 Constraint admissible.
    if ICONC == 0:
        IADCNC = abs(IADCNC)
    else:
        # 6.0 Constraint inadmissible.
        IADCNC = -NC

    # 7.0 Store suppression classification.
    MODIF[NC] = ICONC
    return IADCNC, MODIF


