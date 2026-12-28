"""
C+
C***********************************************************************
C
C Subroutine MPLEX
C
C Purpose: Primal multiplex solver with pivoting, pricing, and reinversion.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List, Tuple

from alplim import MLEVEL, MGOLMX, MVARMX, THDIFF, TINY


def PRICEV(LC: int, LITK: int, PIVEC: List[float], CB: List[List[float]], BINV: List[List[float]]):
    for j in range(1, LC + 1):
        piv = 0.0
        for k in range(1, LC + 1):
            piv += CB[LITK][k] * BINV[k][j]
        PIVEC[j] = piv
    return PIVEC


def RDCOST(
    LC: int,
    LITK: int,
    TTV: int,
    NBV: List[int],
    CHECK: List[int],
    PIVEC: List[float],
    AMAT: List[List[float]],
    DJ: List[float],
    C2: List[List[float]],
) -> int:
    dm = THDIFF
    iq = 0
    for j in range(1, TTV + 1):
        if abs(NBV[j]) == 999 and CHECK[j] != 1:
            zrj = 0.0
            for i in range(1, LC + 1):
                zrj += PIVEC[i] * AMAT[i][j]
            DJ[j] = zrj - C2[LITK][j]

            if NBV[j] == -999 and DJ[j] > dm:
                dm = DJ[j]
                iq = j
            if NBV[j] == 999 and -DJ[j] > dm:
                dm = -DJ[j]
                iq = j
    return iq


def ENTCOL(LC: int, IQ: int, ALPHA: List[float], BINV: List[List[float]], AMAT: List[List[float]]):
    for k in range(1, LC + 1):
        ALPHA[k] = 0.0
        for j in range(1, LC + 1):
            ALPHA[k] += BINV[k][j] * AMAT[j][IQ]
    return ALPHA


def RTEST(
    LC: int,
    IQ: int,
    BVV: List[int],
    NBV: List[int],
    ALPHA: List[float],
    BU: List[float],
    XB: List[float],
) -> Tuple[int, float, bool]:
    ip = 0
    lsetlw = True

    if NBV[IQ] == 999:
        isadj = -1
    else:
        isadj = 1

    if BU[IQ] > 0.0:
        thetap = BU[IQ]
        lfirst = False
    else:
        thetap = 0.0
        lfirst = True

    for i in range(1, LC + 1):
        s = isadj * ALPHA[i]
        if s > THDIFF:
            theta = isadj * (XB[i] / ALPHA[i])
            if theta < thetap or lfirst:
                thetap = theta
                ip = i
                lsetlw = True
                lfirst = False
        elif s < -THDIFF and BU[BVV[i]] > 0.0:
            theta = -isadj * ((BU[BVV[i]] - XB[i]) / ALPHA[i])
            if theta < thetap or lfirst:
                thetap = theta
                ip = i
                lsetlw = False
                lfirst = False

    return ip, thetap, lsetlw


def UPDBAS(
    LITK: int,
    LC: int,
    IP: int,
    IQ: int,
    BVV: List[int],
    NBV: List[int],
    ALPHA: List[float],
    BU: List[float],
    C2: List[List[float]],
    THETAP: float,
    CB: List[List[float]],
    XB: List[float],
    LSETLW: bool,
):
    if NBV[IQ] == -999:
        for i in range(1, LC + 1):
            XB[i] = XB[i] - ALPHA[i] * THETAP
        XB[IP] = THETAP
    else:
        for i in range(1, LC + 1):
            XB[i] = XB[i] + ALPHA[i] * THETAP
        XB[IP] = BU[IQ] - THETAP

    if LSETLW:
        NBV[BVV[IP]] = -999
    else:
        NBV[BVV[IP]] = 999

    BVV[IP] = IQ
    NBV[IQ] = IP
    CB[LITK][IP] = C2[LITK][IQ]

    return BVV, NBV, CB, XB


def NEWRHS(
    LC: int,
    IQ: int,
    IP: int,
    NBV: List[int],
    BU: List[float],
    XB: List[float],
    ALPHA: List[float],
) -> Tuple[int, float, List[int], List[float]]:
    errinv = 0.0
    ip = IP

    if NBV[IQ] == 999:
        NBV[IQ] = -999
        for i in range(1, LC + 1):
            XB[i] = XB[i] + ALPHA[i] * BU[IQ]
    elif BU[IQ] >= 0.0:
        NBV[IQ] = 999
        for i in range(1, LC + 1):
            XB[i] = XB[i] - ALPHA[i] * BU[IQ]
    else:
        ip = -1

    return ip, errinv, NBV, XB


def CHKBXB(
    LC: int,
    NRV: int,
    BVV: List[int],
    NBV: List[int],
    AMAT: List[List[float]],
    B: List[float],
    BU: List[float],
    XB: List[float],
) -> Tuple[float, int]:
    errmax = 0.0
    ierror = 0
    upnsvs = [0.0] * (MGOLMX + 1)

    for j in range(1, NRV + 1):
        if NBV[j] == 999:
            for i in range(1, LC + 1):
                upnsvs[i] += AMAT[i][j] * BU[j]

    for i in range(1, LC + 1):
        bxb = 0.0
        for j in range(1, LC + 1):
            bxb += AMAT[i][BVV[j]] * XB[j]
        bxb += upnsvs[i]
        bxb -= B[i]
        errnrm = abs(bxb)
        if errnrm > errmax:
            errmax = errnrm
            ierror = i

    return errmax, ierror


def CALCXB(
    LC: int,
    NRV: int,
    NBV: List[int],
    AMAT: List[List[float]],
    B: List[float],
    BU: List[float],
    BINV: List[List[float]],
    XB: List[float],
):
    upnsvs = [0.0] * (MGOLMX + 1)
    for j in range(1, NRV + 1):
        if NBV[j] == 999:
            for i in range(1, LC + 1):
                upnsvs[i] += AMAT[i][j] * BU[j]

    for i in range(1, LC + 1):
        XB[i] = 0.0
        for j in range(1, LC + 1):
            XB[i] += BINV[i][j] * B[j]

    for i in range(1, LC + 1):
        for j in range(1, LC + 1):
            XB[i] -= BINV[i][j] * upnsvs[j]

    return XB


def PFRINV(LC: int, IP: int, ALPHA: List[float], BINV: List[List[float]]):
    rowip = [0.0] * (MGOLMX + 1)
    for j in range(1, LC + 1):
        rowip[j] = BINV[IP][j]

    for j in range(1, LC + 1):
        for i in range(1, LC + 1):
            if i == IP:
                BINV[i][j] = rowip[j] / ALPHA[i]
            else:
                BINV[i][j] = BINV[i][j] - rowip[j] * ALPHA[i] / ALPHA[IP]
            if abs(BINV[i][j]) < TINY:
                BINV[i][j] = 0.0
    return BINV


def SEIGHT(
    LC: int,
    TTV: int,
    LITK: int,
    BVV: List[int],
    DJ: List[float],
    CHECK: List[int],
    C2: List[List[float]],
    CB: List[List[float]],
    NBV: List[int],
) -> int:
    for i in range(1, TTV + 1):
        if NBV[i] == -999:
            if DJ[i] < 0.0:
                CHECK[i] = 1
        elif NBV[i] == 999:
            if DJ[i] > 0.0:
                CHECK[i] = 1

    LITK += 1
    for i in range(1, LC + 1):
        CB[LITK][i] = C2[LITK][BVV[i]]

    return LITK


def LUDCMP(A: List[List[float]], N: int, INDX: List[int], D: float) -> Tuple[List[List[float]], List[int], float, bool]:
    lsingm = False
    vv = [0.0] * (MGOLMX + 1)
    d = D

    for i in range(1, N + 1):
        aamax = 0.0
        for j in range(1, N + 1):
            aamax = max(aamax, abs(A[i][j]))
        if aamax == 0.0:
            lsingm = True
            return A, INDX, d, lsingm
        vv[i] = 1.0 / aamax

    for j in range(1, N + 1):
        for i in range(1, j):
            s = A[i][j]
            for k in range(1, i):
                s -= A[i][k] * A[k][j]
            A[i][j] = s

        aamax = 0.0
        imax = j
        for i in range(j, N + 1):
            s = A[i][j]
            for k in range(1, j):
                s -= A[i][k] * A[k][j]
            A[i][j] = s
            dum = vv[i] * abs(s)
            if dum >= aamax:
                imax = i
                aamax = dum

        if j != imax:
            for k in range(1, N + 1):
                dum = A[imax][k]
                A[imax][k] = A[j][k]
                A[j][k] = dum
            d = -d
            vv[imax] = vv[j]

        INDX[j] = imax
        if A[j][j] == 0.0:
            A[j][j] = TINY
        if j != N:
            dum = 1.0 / A[j][j]
            for i in range(j + 1, N + 1):
                A[i][j] *= dum

    return A, INDX, d, lsingm


def LUBKSB(A: List[List[float]], N: int, INDX: List[int], Bv: List[float]) -> List[float]:
    ii = 0
    for i in range(1, N + 1):
        ll = INDX[i]
        s = Bv[ll]
        Bv[ll] = Bv[i]
        if ii != 0:
            for j in range(ii, i):
                s -= A[i][j] * Bv[j]
        elif s != 0.0:
            ii = i
        Bv[i] = s

    for i in range(N, 0, -1):
        s = Bv[i]
        if i < N:
            for j in range(i + 1, N + 1):
                s -= A[i][j] * Bv[j]
        Bv[i] = s / A[i][i]
    return Bv


def INVERS(N: int, AT: List[List[float]], YT: List[List[float]]) -> Tuple[List[List[float]], bool]:
    A = [[0.0] * (MGOLMX + 1) for _ in range(MGOLMX + 1)]
    Y = [[0.0] * (MGOLMX + 1) for _ in range(MGOLMX + 1)]
    INDX = [0] * (MGOLMX + 1)
    d = 1.0

    for i in range(1, N + 1):
        for j in range(1, N + 1):
            A[i][j] = AT[i][j]

    A, INDX, d, lsingm = LUDCMP(A, N, INDX, d)
    if lsingm:
        return YT, True

    for i in range(1, N + 1):
        for j in range(1, N + 1):
            if abs(A[i][j]) < TINY * TINY:
                A[i][j] = 0.0

    for i in range(1, N + 1):
        for j in range(1, N + 1):
            Y[i][j] = 0.0
        Y[i][i] = 1.0

    for j in range(1, N + 1):
        col = [0.0] * (MGOLMX + 1)
        for i in range(1, N + 1):
            col[i] = Y[i][j]
        col = LUBKSB(A, N, INDX, col)
        for i in range(1, N + 1):
            Y[i][j] = col[i]

    for i in range(1, N + 1):
        for j in range(1, N + 1):
            YT[i][j] = Y[i][j]

    return YT, False


def REINVR(LC: int, BVV: List[int], AMAT: List[List[float]], BINV: List[List[float]]) -> Tuple[List[List[float]], bool]:
    basis = [[0.0] * (MGOLMX + 1) for _ in range(MGOLMX + 1)]
    for i in range(1, LC + 1):
        for j in range(1, LC + 1):
            basis[i][j] = 1.0 if i == j else 0.0

    for j in range(1, LC + 1):
        ie = BVV[j]
        for i in range(1, LC + 1):
            basis[i][j] = AMAT[i][ie]

    BINV, lsingm = INVERS(LC, basis, BINV)
    return BINV, lsingm


def ECOMP(
    NP1: int,
    NP2: int,
    NV1: int,
    NV2: int,
    NBV: List[int],
    BU: List[float],
    C2: List[List[float]],
    XB: List[float],
    X00: List[float],
    ZZ: List[float],
):
    for k in range(NP1, NP2 + 1):
        ZZ[k] = 0.0
        for j in range(NV1, NV2 + 1):
            if NBV[j] == -999:
                X00[j] = 0.0
            elif NBV[j] == 999:
                ZZ[k] += C2[k][j] * BU[j]
                X00[j] = BU[j]
            else:
                i = NBV[j]
                ZZ[k] += C2[k][j] * XB[i]
                X00[j] = XB[i]
    return X00, ZZ


def MPLEX(
    NUOUT: int,
    LC: int,
    LITK: int,
    NP: int,
    NRV: int,
    TTV: int,
    C2: List[List[float]],
    CB: List[List[float]],
    AMAT: List[List[float]],
    BL: List[float],
    BU: List[float],
    BVV: List[int],
    NBV: List[int],
    BINV: List[List[float]],
    B: List[float],
    XB: List[float],
    X00: List[float],
    ZZ: List[float],
):
    ldeb = True
    errlim = 1.0e-5
    errinv = 0.0
    iter1 = 0
    lsingm = False
    ierrow = 0

    check = [0] * (MVARMX + 1)
    alpha = [0.0] * (MGOLMX + 1)
    dj = [0.0] * (MVARMX + 1)
    pivec = [0.0] * (MGOLMX + 1)

    while True:
        iter1 += 1
        PRICEV(LC, LITK, pivec, CB, BINV)
        iq = RDCOST(LC, LITK, TTV, NBV, check, pivec, AMAT, dj, C2)

        goto_step8 = False
        if iq == 0:
            goto_step8 = True
        else:
            ENTCOL(LC, iq, alpha, BINV, AMAT)
            ip, thetap, lsetlw = RTEST(LC, iq, BVV, NBV, alpha, BU, XB)

            if ip <= 0:
                ip, errinv, NBV, XB = NEWRHS(LC, iq, ip, NBV, BU, XB, alpha)
                errinv, ierrow = CHKBXB(LC, NRV, BVV, NBV, AMAT, B, BU, XB)
                if errinv > errlim:
                    if ldeb:
                        pass
                    BINV, lsingm = REINVR(LC, BVV, AMAT, BINV)
                    if lsingm:
                        break
                    XB = CALCXB(LC, NRV, NBV, AMAT, B, BU, BINV, XB)
                if ip < 0:
                    goto_step8 = True
            else:
                BVV, NBV, CB, XB = UPDBAS(
                    LITK, LC, ip, iq, BVV, NBV, alpha, BU, C2, thetap, CB, XB, lsetlw
                )
                if ip < 0:
                    goto_step8 = True
                else:
                    if abs(alpha[ip]) < 1.0e-8:
                        errinv = 1000.0
                    else:
                        errinv, ierrow = CHKBXB(LC, NRV, BVV, NBV, AMAT, B, BU, XB)
                    if errinv > errlim:
                        BINV, lsingm = REINVR(LC, BVV, AMAT, BINV)
                        if lsingm:
                            break
                        XB = CALCXB(LC, NRV, NBV, AMAT, B, BU, BINV, XB)
                    else:
                        BINV = PFRINV(LC, ip, alpha, BINV)

        if not goto_step8:
            continue

        if LITK == NP:
            break

        LITK = SEIGHT(LC, TTV, LITK, BVV, dj, check, C2, CB, NBV)

    errinv, ierrow = CHKBXB(LC, NRV, BVV, NBV, AMAT, B, BU, XB)
    if errinv > errlim:
        BINV, lsingm = REINVR(LC, BVV, AMAT, BINV)
        if not lsingm:
            XB = CALCXB(LC, NRV, NBV, AMAT, B, BU, BINV, XB)

    ECOMP(1, NP, 1, TTV, NBV, BU, C2, XB, X00, ZZ)
    for i in range(1, NRV + 1):
        X00[i] = X00[i] + BL[i]

    return X00, ZZ, (not lsingm)




