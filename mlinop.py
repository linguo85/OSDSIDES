"""
C+
C***********************************************************************
C
C Subroutine MLINOP
C
C Purpose: LP driver: transform/setup tableau, call MPLEX, export solution.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List

from alplim import MLEVEL, MGOLMX, MVARMX, THDIFF
from mplex import MPLEX, PRICEV


def TRFORM(LC: int, NRV: int, TTV: int, BL: List[float], BU: List[float], AMAT: List[List[float]], B: List[float], TB: List[float]):
    """Fortran-equivalent tableau transformation for lower bounds and negative RHS."""
    for j in range(1, NRV + 1):
        if BL[j] != 0.0:
            if BU[j] > 0.0:
                BU[j] = BU[j] - BL[j]
            for ii in range(1, LC + 1):
                B[ii] = B[ii] - AMAT[ii][j] * BL[j]

    for ii in range(1, LC + 1):
        TB[ii] = B[ii]
        if B[ii] < 0.0:
            B[ii] = -B[ii]
            for j in range(1, TTV + 1):
                AMAT[ii][j] = -AMAT[ii][j]

    return BL, BU, AMAT, B, TB


def MSETUP(LC: int, LITK: int, NP: int, NRV: int, TTV: int, C2: List[List[float]], AMAT: List[List[float]], BL: List[float], BU: List[float], B: List[float], TB: List[float], CB: List[List[float]], BVV: List[int], NBV: List[int], BINV: List[List[float]], XB: List[float]):
    """Initial basis setup (structure preserved from original routine)."""
    for j in range(1, TTV + 1):
        NBV[j] = -999

    for j in range(1, LC + 1):
        BVV[j] = 0

    ij = 1
    for i in range(NRV + 1, TTV + 1, 2):
        if ij > LC:
            break
        BVV[ij] = i + 1 if (TB[ij] < 0.0 and i + 1 <= TTV) else i
        ij += 1

    for i in range(1, LC + 1):
        ivar = BVV[i]
        if ivar <= 0 or ivar > TTV:
            continue
        NBV[ivar] = i
        CB[LITK][i] = C2[LITK][ivar]

    for i in range(1, LC + 1):
        for j in range(1, LC + 1):
            BINV[i][j] = 1.0 if i == j else 0.0

    for i in range(1, LC + 1):
        XB[i] = B[i]

    return CB, BVV, NBV, BINV, XB


def ZERONE(
    NUOUT: int,
    LC: int,
    LITK: int,
    NP: int,
    NRV: int,
    NSFIX: int,
    NVSEL: int,
    TTV: int,
    BVV: List[int],
    NBV: List[int],
    AMAT: List[List[float]],
    B: List[float],
    BINV: List[List[float]],
    BL: List[float],
    BU: List[float],
    C2: List[List[float]],
    CB: List[List[float]],
    TB: List[float],
    XB: List[float],
    X00: List[float],
    ZZ: List[float],
):
    """Python translation of ZERONE (Fortran structure retained)."""
    if NVSEL <= 0:
        return X00, ZZ

    eps2 = 0.001
    eps3 = 0.499
    iter2 = 1
    ncv = NRV - (NVSEL - NSFIX)

    lc_work = LC
    ttv_work = TTV
    litk_work = LITK

    while True:
        ttv1 = ttv_work + 2
        lc1 = lc_work + 1

        iloc = 0
        vloc = 1.0

        # Locate first selection variable closest to 1 but not 0/1.
        for i in range(ncv + 1, NRV + 1):
            if X00[i] * (1.0 - X00[i]) > 0.0:
                if (1.0 - X00[i]) < vloc:
                    iloc = i
                    vloc = 1.0 - X00[i]

        # All selection variables close to 0/1 values.
        if iloc == 0:
            break

        # Expand objective matrix with one additional goal at level 1.
        for i in range(1, NP + 1):
            for j in range(ttv1 - 1, ttv1 + 1):
                C2[i][j] = 0.0

        if vloc <= 0.5:
            C2[1][ttv1 - 1] = 1.0
            C2[1][ttv1] = 0.0
        else:
            C2[1][ttv1 - 1] = 0.0
            C2[1][ttv1] = 1.0

        # Add one row to AMAT and two columns for deviation variables.
        for i in range(1, lc1 + 1):
            AMAT[i][ttv1 - 1] = 0.0
            AMAT[i][ttv1] = 0.0

        for j in range(1, ttv1 + 1):
            AMAT[lc1][j] = 0.0
            if j == iloc:
                AMAT[lc1][j] = 1.0

        AMAT[lc1][ttv1 - 1] = 1.0
        AMAT[lc1][ttv1] = -1.0

        if vloc <= 0.5:
            B[lc1] = 1.0
        else:
            B[lc1] = 0.0

        # Bounds for new deviation variables.
        BU[ttv1 - 1] = -1.0
        BU[ttv1] = -1.0
        BL[ttv1 - 1] = 0.0
        BL[ttv1] = 0.0

        litk_work = 1
        ttv_work = ttv1
        lc_work = lc1

        MSETUP(lc_work, litk_work, NP, NRV, ttv_work,
               C2, AMAT, BL, BU, B, TB, CB, BVV, NBV, BINV, XB)
        MPLEX(NUOUT, lc_work, litk_work, NP, NRV, ttv_work,
              C2, CB, AMAT, BL, BU, BVV, NBV, BINV, B, XB,
              X00, ZZ)

        iter2 += 1

    # Restore local dimensions as in Fortran.
    lc_work = lc1 - iter2
    ttv_work = ttv1 - 2 * iter2

    # Correct round-off to exact 0/1.
    for i in range(ncv + 1, NRV + 1):
        if X00[i] > 0.995:
            X00[i] = 1.0
        if X00[i] < 0.005:
            X00[i] = 0.0

    return X00, ZZ


def MLINOP(
    NUOUT: int,
    NCOL: int,
    NDESV: int,
    NFIX: int,
    NRFIX: int,
    NMPRI: int,
    NROW: int,
    NVSEL: int,
    AMATX: List[List[float]],
    BLO: List[float],
    BUP: List[float],
    BRHS: List[float],
    CTWO: List[List[float]],
    DJMAT: List[List[float]],
    XVAL: List[float],
    ZVAL: List[float],
):
    """Python translation of MLINOP with MPLEX backend."""

    NP = NMPRI + 1
    LC = NROW
    NRV = NDESV - NFIX
    TTV = NCOL

    BVV = [0] * (MGOLMX + 1)
    NBV = [0] * (MVARMX + 1)

    AMAT = [[0.0] * (MVARMX + 1) for _ in range(MGOLMX + 1)]
    B = [0.0] * (MGOLMX + 1)
    BINV = [[0.0] * (MGOLMX + 1) for _ in range(MGOLMX + 1)]
    BL = [0.0] * (MVARMX + 1)
    BU = [0.0] * (MVARMX + 1)
    CB = [[0.0] * (MVARMX + 1) for _ in range(MLEVEL + 1)]
    C2 = [[0.0] * (MVARMX + 1) for _ in range(MLEVEL + 1)]
    PIVEC = [0.0] * (MGOLMX + 1)
    TB = [0.0] * (MGOLMX + 1)
    XB = [0.0] * (MGOLMX + 1)
    X00 = [0.0] * (MVARMX + 1)
    ZZ = [0.0] * (MLEVEL + 1)

    for i in range(1, TTV + 1):
        BU[i] = BUP[i]
        BL[i] = BLO[i]

    for i in range(1, NP + 1):
        for j in range(1, TTV + 1):
            C2[i][j] = CTWO[i][j]

    for i in range(1, LC + 1):
        for j in range(1, TTV + 1):
            AMAT[i][j] = AMATX[i][j]
        B[i] = BRHS[i]

    LITK = 1

    TRFORM(LC, NRV, TTV, BL, BU, AMAT, B, TB)
    MSETUP(LC, LITK, NP, NRV, TTV, C2, AMAT, BL, BU, B, TB, CB, BVV, NBV, BINV, XB)
    _, _, ok = MPLEX(NUOUT, LC, LITK, NP, NRV, TTV, C2, CB, AMAT, BL, BU, BVV, NBV, BINV, B, XB, X00, ZZ)
    if not ok:
        raise RuntimeError("MLINOP failed: MPLEX did not produce an optimal solution.")

    if NVSEL != 0:
        NSFIX = NFIX - NRFIX
        ZERONE(NUOUT, LC, LITK, NP, NRV, NSFIX, NVSEL, TTV, BVV, NBV,
               AMAT, B, BINV, BL, BU, C2, CB, TB, XB, X00, ZZ)

    for i in range(1, NP + 1):
        ZVAL[i] = ZZ[i]

    for i in range(1, TTV + 1):
        XVAL[i] = X00[i]

    # Keep reduced-cost matrix computation in the same location as Fortran.
    for litk in range(1, NP + 1):
        PRICEV(LC, litk, PIVEC, CB, BINV)
        for j in range(1, TTV + 1):
            zrj = 0.0
            for k in range(1, LC + 1):
                zrj += PIVEC[k] * AMAT[k][j]
            DJMAT[litk][j] = zrj - C2[litk][j]

    return XVAL, ZVAL, DJMAT






