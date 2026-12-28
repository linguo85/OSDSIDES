"""
C+
C***********************************************************************
C
C Subroutine CONVER
C
C Purpose: Convergence/stationarity checks for design and deviation states.
C
C***********************************************************************
C-
"""
from alputl import LEXSML


def _lvcequ_1based(n, xnew, xold, frac):
    for j in range(1, n + 1):
        if abs(float(xnew[j]) - float(xold[j])) > float(frac[j]):
            return False
    return True


def CONVER(
    NX, NZ, J2, JSTAR,
    XSTAR, X1, X2, ZSTAR, Z1, Z2,
    FRACX, FRACZ,
    LCONSV=False, LCONDF=False, LIMPRV=False
):
    LCONSV = False
    LCONDF = False
    LIMPRV = False

    if _lvcequ_1based(NZ, Z1, Z2, FRACZ):
        LCONDF = True
    if _lvcequ_1based(NX, X1, X2, FRACX):
        LCONSV = True

    # If Z2 is lesser than Z1, move X1 to X2
    if LEXSML(NZ, Z2, Z1):
        LIMPRV = True
        for j in range(1, NX + 1):
            X1[j] = X2[j]
        for k in range(1, NZ + 1):
            Z1[k] = Z2[k]

    # If Z1 is lesser than ZSTAR, move XSTAR to X1
    if LEXSML(NZ, Z1, ZSTAR):
        for j in range(1, NX + 1):
            XSTAR[j] = X1[j]
        for k in range(1, NZ + 1):
            ZSTAR[k] = Z1[k]
        JSTAR = J2

    return JSTAR, LCONSV, LCONDF, LIMPRV



