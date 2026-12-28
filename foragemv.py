"""
C+
C***********************************************************************
C
C Subroutine FORAGEMV
C
C Purpose: Solve the discrete problem (Fortran-structure translation).
C
C***********************************************************************
C-
"""

from __future__ import annotations

import math

from alplim import MDESV, MDSCV
from foragept import OBJEC as _OBJEC


def _alloc_3d(n1, n2, n3, fill=0):
    return [[[fill] * (n3 + 1) for _ in range(n2 + 1)] for _ in range(n1 + 1)]


def _discretize_reals_first_restart(NDESV, NRELV, DESVAR, XX, NVALS, INDEX, VBOUNS, IACTVR):
    contstep = 0.1
    for j in range(1, NRELV + 1):
        if IACTVR[j] == 0:
            NVALS[j] = 1
            INDEX[j] = 1
            XX[j][1] = DESVAR[j]
            continue

        denom = (VBOUNS[2][j] - VBOUNS[1][j])
        if abs(denom) <= 1.0e-30:
            dvt = 0.5
        else:
            dvt = (DESVAR[j] - VBOUNS[1][j]) / denom

        idx = int(round(dvt / contstep)) + 1
        if idx < 1 or idx > 11:
            idx = 6
            DESVAR[j] = 0.5 * (VBOUNS[2][j] + VBOUNS[1][j])

        INDEX[j] = idx
        NVALS[j] = 11

        cont = 0.0
        for k in range(1, 12):
            XX[j][k] = cont * (VBOUNS[2][j] - VBOUNS[1][j]) + VBOUNS[1][j]
            cont += contstep


def OBJEC(CONVIO, DEVFUN, IPATH, NDESV, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA):
    return _OBJEC(CONVIO, DEVFUN, IPATH, NDESV, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA)


def LOCL(
    NROW, NRELV, NDISV, NVALS, OLDZ, OLDC, RESTART,
    DESVAR, XX, BESTINDX, INDEX, MAXIT,
    MEM, DFLAG, DFLAG2, TEMPX, BESTX, BSTZ,
    MEMPLC, NUMBST, SCHEMA, REPEAT, DFNCOF,
    NMPRI, NNLTOT, NNLCON, NNLGOA, IPATH, FEASFL, MEMLIM,
    NNINDX, NSIZE, IACTVR,
):
    ITBST = 0
    if RESTART == 1:
        if OLDC > 0.005:
            BSTZ = 1000.0 * OLDC
            CURBST = BSTZ
        else:
            BSTZ = OLDZ
            CURBST = OLDZ
    else:
        CURBST = OLDZ

    LISTL = MEMLIM
    STCNT = 0
    ASPCNT = 0

    for L in range(1, MAXIT + 1):
        DZBEST = 1.0e10
        FEASFL = 1
        BESTPOS = 1
        BESTINDX = INDEX[1] if len(INDEX) > 1 else 1

        # Diversification (close to Fortran behavior)
        dyndiv = max(1, int(round(MAXIT / 5.0)))
        if MAXIT < 100:
            dyndiv = max(1, int(round(MAXIT / 4.0)))
        if MAXIT < 20:
            dyndiv = max(1, int(round(MAXIT / 2.0)))

        for i in range(1, NRELV + NDISV + 1):
            if IACTVR[i] == 0:
                continue
            DFLAG[i][INDEX[i]] += 1
            if dyndiv > 0 and (DFLAG[i][INDEX[i]] % dyndiv) == 0:
                mid = (NVALS[i] + 1) // 2
                if INDEX[i] <= mid:
                    INDEX[i] = NVALS[i]
                else:
                    INDEX[i] = 1
                DESVAR[i] = XX[i][INDEX[i]]
                DFLAG2[i][INDEX[i]] = 1

        for J in range(1, NRELV + NDISV + 1):
            if IACTVR[J] == 0:
                continue
            for K in range(1, NVALS[J] + 1):
                if abs(INDEX[J] - K) >= NSIZE or K == INDEX[J]:
                    continue

                for I in range(1, NRELV + NDISV + 1):
                    TEMPX[I] = DESVAR[I]
                TEMPX[J] = XX[J][K]

                CONVIO, DEVF = OBJEC(
                    0.0, 0.0, IPATH, NROW, TEMPX, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA
                )

                if (CONVIO > 0.0 and NRELV == 0) or (CONVIO > 0.10 and NRELV > 0):
                    NEWZ = 1000.0 * CONVIO
                else:
                    FEASFL = 0
                    NEWZ = DEVF

                # Schema insertion (best NUMBST only)
                for N in range(1, NUMBST + 1):
                    if NEWZ < SCHEMA[N][1]:
                        for II in range(NUMBST, N, -1):
                            for MM in range(1, NROW + 2):
                                SCHEMA[II][MM] = SCHEMA[II - 1][MM]
                        SCHEMA[N][1] = NEWZ
                        for MM in range(2, NROW + 2):
                            SCHEMA[N][MM] = TEMPX[MM - 1]
                        break

                DE = NEWZ - OLDZ
                if DE < DZBEST:
                    memflag = 0
                    if MEM[J][INDEX[J]][K] > 0 and (MEM[J][INDEX[J]][K] + LISTL > L):
                        memflag = 1

                    if memflag == 1:
                        if NEWZ < BSTZ:
                            ASPCNT += 1
                            CURBST = NEWZ
                            DZBEST = DE
                            BESTPOS = J
                            BESTINDX = K
                        else:
                            STCNT += 1
                    else:
                        CURBST = NEWZ
                        DZBEST = DE
                        BESTPOS = J
                        BESTINDX = K

        MEM[BESTPOS][INDEX[BESTPOS]][BESTINDX] = L
        INDEX[BESTPOS] = BESTINDX
        DESVAR[BESTPOS] = XX[BESTPOS][BESTINDX]

        CONVIO, DEVF = OBJEC(0.0, 0.0, IPATH, NROW, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA)
        if (CONVIO > 0.0 and NRELV == 0) or (CONVIO > 0.10 and NRELV > 0):
            CURBST = 1000.0 * CONVIO
        else:
            CURBST = DEVF

        # Dynamic memory length reduction
        v = (MEMLIM ** 2) * (1.0 - (L * L) / float(MAXIT * MAXIT))
        if v < 0.0:
            v = 0.0
        LISTL = int(round(math.sqrt(v)))

        OLDZ = CURBST
        if CURBST < BSTZ:
            BSTZ = CURBST
            ITBST = L
            for M in range(1, NROW + 1):
                BESTX[M] = DESVAR[M]
            for M in range(1, NRELV + NDISV + 1):
                NNINDX[M] = INDEX[M]

    return BESTINDX, FEASFL, BSTZ, ITBST, STCNT, ASPCNT


def FORAGEMV(
    NDITER, DESVAR, NDESV, NRELV, NDISV,
    XX, NVALS, IPATH, NNLTOT, NOUT,
    NNLCON, NNLGOA, DFNCOF, NMPRI, INDEX, VBOUNS,
    IACTVR,
):
    # Parameters from Fortran
    NN = 1
    NUMBST = 10
    NSIZE = 4

    eff = 1.0
    for i in range(NRELV + 1, NRELV + NDISV + 1):
        eff *= max(1, int(NVALS[i]))
    for _ in range(1, NRELV + 1):
        eff *= 11.0

    if eff <= 0.0:
        eff = 1.0
    effa = math.exp(-max(0.0, math.log10(eff)))
    MAXIT = max(1, int(round(effa * eff)))
    MEMLIM = max(1, int(round(MAXIT / 5.0)))

    MEM = _alloc_3d(MDESV, MDSCV, MDSCV, 0)
    DFLAG = [[0] * (MDSCV + 1) for _ in range(MDESV + 1)]
    DFLAG2 = [[0] * (MDSCV + 1) for _ in range(MDESV + 1)]
    REPEAT = _alloc_3d(MDESV, MDSCV, MDSCV, 0)

    TEMPX = [0.0] * (NDESV + 1)
    BESTX = [0.0] * (NDESV + 1)
    ABESTX = [0.0] * (NDESV + 1)
    MEMPLC = [0] * (NDESV + 1)
    NNINDX = [0] * (NDESV + 1)
    FIINDX = [0] * (NDESV + 1)

    SCHEMA = [[0.0] * (NDESV + 2) for _ in range(NUMBST + 1)]

    for i in range(1, NDESV + 1):
        TEMPX[i] = DESVAR[i]
        BESTX[i] = DESVAR[i]
        ABESTX[i] = DESVAR[i]

    FEASFL = 0
    CONVIO, DEVFUN = OBJEC(0.0, 0.0, IPATH, NDESV, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA)
    STARTOBJ = DEVFUN
    STARTCON = CONVIO

    ALLBEST = 1.0e7

    for restart in range(1, NN + 1):
        if restart == 1:
            _discretize_reals_first_restart(
                NDESV, NRELV, DESVAR, XX, NVALS, INDEX, VBOUNS, IACTVR
            )

        if NDITER == 1 and restart == 1:
            for k in range(1, NUMBST + 1):
                SCHEMA[k][1] = 100000.0

        for n in range(1, NRELV + NDISV + 1):
            for k in range(1, max(1, int(NVALS[n])) + 1):
                DFLAG[n][k] = 0
                DFLAG2[n][k] = 0

        BESTINDX = INDEX[1] if (NRELV + NDISV) >= 1 else 1
        BESTINDX, FEASFL, BESTOBJ, _, _, _ = LOCL(
            NDESV, NRELV, NDISV, NVALS, STARTOBJ, STARTCON, restart,
            DESVAR, XX, BESTINDX, INDEX, MAXIT,
            MEM, DFLAG, DFLAG2, TEMPX, BESTX, STARTOBJ,
            MEMPLC, NUMBST, SCHEMA, REPEAT, DFNCOF,
            NMPRI, NNLTOT, NNLCON, NNLGOA, IPATH, FEASFL, MEMLIM,
            NNINDX, NSIZE, IACTVR,
        )

        if BESTOBJ <= ALLBEST:
            ALLBEST = BESTOBJ
            for m in range(1, NDESV + 1):
                ABESTX[m] = BESTX[m]
            for m in range(1, NRELV + NDISV + 1):
                FIINDX[m] = NNINDX[m]

    for j in range(1, NDESV + 1):
        DESVAR[j] = ABESTX[j]
    for j in range(1, NRELV + NDISV + 1):
        INDEX[j] = FIINDX[j]

    return DESVAR, INDEX
