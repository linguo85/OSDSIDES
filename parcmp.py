"""
C+
C***********************************************************************
C
C Subroutine PARCMP
C
C Purpose: Parameter/vector comparison helpers used by optimization loops.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List, Tuple

from alplim import MATTRB, MPAIRS, THDIFF


def MATMUL(N: int, A: List[List[float]], X: List[float], B: List[float]):
    for j in range(1, N + 1):
        s = 0.0
        for k in range(1, N + 1):
            s += A[j][k] * X[k]
        B[j] = s
    return B


def _vecsum(n: int, x: List[float]) -> float:
    s = 0.0
    for i in range(1, n + 1):
        s += x[i]
    return s


def _vecmax(n: int, x: List[float]) -> float:
    m = abs(x[1]) if n > 0 else 0.0
    for i in range(1, n + 1):
        if abs(x[i]) > m:
            m = abs(x[i])
    return m


def EIGEN(NG: int, DMAT: List[List[float]], XXX: List[float], XBIG: float, CRATIO: float):
    rindex = [0.0, 0.001, 0.001, 0.58, 0.9, 1.12, 1.24, 1.32, 1.41, 1.45,
              1.49, 1.51, 1.48, 1.56, 1.57, 1.59, 1.6, 1.6, 1.6, 1.6,
              1.6, 1.6, 1.6, 1.6, 1.6, 1.6]

    num = NG
    xold = 0.0
    rstore = [0.0] * (MATTRB + 1)

    XXX[1] = 1.0
    for i in range(2, num + 1):
        XXX[i] = 0.0

    for _ in range(50):
        MATMUL(num, DMAT, XXX, rstore)
        for i in range(1, num + 1):
            XXX[i] = rstore[i]
        XBIG = _vecmax(num, XXX)
        if abs(XBIG) <= THDIFF:
            break
        for i in range(1, num + 1):
            XXX[i] /= XBIG

        # Key numerical comment:
        # The convergence test is kept identical to the original formula.
        if abs(1.0 - xold / XBIG) > THDIFF:
            xold = XBIG
        else:
            break

    sumeig = _vecsum(num, XXX)
    if abs(sumeig) > THDIFF:
        for i in range(1, num + 1):
            XXX[i] /= sumeig

    if num <= 1:
        cindex = 0.0
        CRATIO = 0.0
    else:
        cindex = (XBIG - float(num)) / float(num - 1)
        rdum = rindex[num] if num <= 25 else rindex[25]
        CRATIO = 0.0 if abs(rdum) <= THDIFF else cindex / rdum

    return XXX, XBIG, CRATIO


def SELCYC(NUOUT: int, NATTRB: int, DMAT: List[List[float]], FATAL: bool):
    # Lightweight cycle detector for triads a_ij*a_jk*a_ki.
    # We keep this as advisory only (does not stop execution).
    bad = False
    for i in range(1, NATTRB + 1):
        for j in range(1, NATTRB + 1):
            if j == i:
                continue
            for k in range(1, NATTRB + 1):
                if k == i or k == j:
                    continue
                p = DMAT[i][j] * DMAT[j][k] * DMAT[k][i]
                if p > 9.0 or p < (1.0 / 9.0):
                    bad = True
    return bad or FATAL


def PCIMPR(NUOUT: int, NATTRB: int, NPAIRS: int, RIMPNM: List[float], KONE: List[int], KTWO: List[int], WRAT: List[float]):
    rows = []
    for i in range(1, NPAIRS + 1):
        j = KONE[i]
        k = KTWO[i]
        wrcmp = RIMPNM[j] / RIMPNM[k] if abs(RIMPNM[k]) > THDIFF else 0.0
        diff = abs(wrcmp / WRAT[i] - 1.0) if abs(WRAT[i]) > THDIFF else 0.0
        rows.append((i, WRAT[i], wrcmp, diff * 100.0))
    return rows


def PARCMP(
    NUOUT: int,
    NATTRB: int,
    NPAIRS: int,
    KONE: List[int],
    KTWO: List[int],
    IDATTB: List[str],
    WRAT: List[float],
    RIMPNM: List[float],
    FATAL: bool,
):
    jmax = (NATTRB * (NATTRB - 1)) // 2
    if NPAIRS > jmax:
        return RIMPNM, True, 0.0, 0.0, []

    dmat = [[1.0] * (MATTRB + 1) for _ in range(MATTRB + 1)]
    for i in range(1, NPAIRS + 1):
        j = KONE[i]
        k = KTWO[i]
        if WRAT[i] <= 0.0:
            return RIMPNM, True, 0.0, 0.0, []
        dmat[j][k] = WRAT[i]
        dmat[k][j] = 1.0 / WRAT[i]

    FATAL = SELCYC(NUOUT, NATTRB, dmat, FATAL)

    eigmax = 0.0
    cratio = 0.0
    RIMPNM, eigmax, cratio = EIGEN(NATTRB, dmat, RIMPNM, eigmax, cratio)

    improve_rows = []
    if cratio >= 0.1:
        improve_rows = PCIMPR(NUOUT, NATTRB, NPAIRS, RIMPNM, KONE, KTWO, WRAT)

    return RIMPNM, FATAL, eigmax, cratio, improve_rows


