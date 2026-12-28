"""
C+
C***********************************************************************
C
C Subroutine FORAGEPT
C
C Purpose: Foraging-style discrete search and local improvement routines.
C
C***********************************************************************
C-
"""
from press import USRSET


def _alloc_2d(n1, n2, fill=0):
    return [[fill] * (n2 + 1) for _ in range(n1 + 1)]


def OBJEC(CONVIO, DEVFUN, IPATH, NDESV, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA):
    # C+ Function OBJEC
    # C Purpose: Evaluate the objective function and constraints
    # C Calls to: USRSET
    CONSTR = [0.0] * max(1, NNLTOT)
    GOALS = [0.0] * max(1, NNLTOT)
    x0 = [0.0] * NDESV
    for i in range(1, NDESV + 1):
        x0[i - 1] = DESVAR[i]

    USRSET(IPATH, NDESV, max(NNLTOT, NNLCON, NNLGOA), 0, x0, CONSTR, GOALS)

    # Evaluate constraint violations -  total violation (CONVIO) and deviation from goals (DEVFUN)
    CONVIO = 0.0
    for i in range(1, NNLCON + 1):
        if CONSTR[i - 1] < 0.0:
            CONVIO += abs(CONSTR[i - 1])

    DEVFUN = 0.0
    # Only first priority used (same as original code).
    for j in range(1, NNLGOA + 1):
        for k in range(1, 3):
            DEVFUN += DFNCOF[1][2 * j - 1 + k - 1] * abs(GOALS[j - 1])

    return CONVIO, DEVFUN


# C+ Subroutine LOCL
# C Purpose: Solve the local neighborhood problem
def LOCL(
    NROW, NRELV, NDISV, NVALS, OLDZ, OLDC,
    DESVAR, XX, BESTINDX, INDEX, MAXIT, STMEM, LTMEM,
    STM, LTM, MEM, DFLAG, DFLAG2, TEMPX, BESTX, BSTZ,
    MEMPLC, NUMBST, SCHEMA, REPEAT, DFNCOF,
    NMPRI, NNLTOT, NNLCON, NNLGOA, IPATH, FEASFL, MEMLIM,
):
    ITBST = 0
    if OLDC > 0.005:
        BSTZ = 10.0 * OLDC
        CURBST = OLDC
    else:
        BSTZ = OLDZ
        CURBST = OLDZ

    STCNT = 0
    ASPCNT = 0
    for i in range(NRELV + 1, NRELV + NDISV + 1):
        MEMPLC[i] = INDEX[i]

    BESTPOS = NRELV + 1 if NDISV > 0 else 1
    BESTINDX = INDEX[BESTPOS] if NDISV > 0 else 1

    for L in range(1, MAXIT + 1):
        DZBEST = 1.0e10
        FEASFL = 1
        LISTL = MEMLIM

        # Diversification
        for i in range(NRELV + 1, NRELV + NDISV + 1):
            DFLAG[i][INDEX[i]] += 1
            if (DFLAG[i][INDEX[i]] > 25) and (DFLAG2[i][INDEX[i]] == 0):
                if MEMPLC[i] == NVALS[i]:
                    MEMPLC[i] = NVALS[i] - MEMPLC[i] + 1
                else:
                    MEMPLC[i] = NVALS[i] - MEMPLC[i]
                DESVAR[i] = XX[i][MEMPLC[i]]
                DFLAG2[i][INDEX[i]] = 1
                INDEX[i] = MEMPLC[i]

        # Neighborhood search over discrete variables only
        for J in range(NRELV + 1, NRELV + NDISV + 1):
            for K in range(1, NVALS[J] + 1):
                if abs(INDEX[J] - K) < 5 and K != INDEX[J]:
                    MEMFLAG = 0
                    for I in range(NRELV + 1, NRELV + NDISV + 1):
                        TEMPX[I] = DESVAR[I]
                        MEMPLC[I] = INDEX[I]
                    TEMPX[J] = XX[J][K]
                    MEMPLC[J] = K

                    CONVIO, DEVF = OBJEC(
                        0.0, 0.0, IPATH, NROW, TEMPX, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA
                    )
                    if CONVIO > 0.005:
                        NEWZ = 100.0 * CONVIO
                    else:
                        FEASFL = 0
                        NEWZ = DEVF

                    # Schema identification (2-discrete-variable indexing preserved)
                    SCHFLG = 0
                    if NDISV >= 2 and REPEAT[MEMPLC[NRELV + 1]][MEMPLC[NRELV + 2]] == 0:
                        for N in range(1, NUMBST + 1):
                            if (SCHFLG == 0) and (NEWZ < SCHEMA[N][1]):
                                SCHFLG = 1
                                for I in range(NUMBST, N, -1):
                                    for M in range(1, NROW + 2):
                                        SCHEMA[I][M] = SCHEMA[I - 1][M]
                                SCHEMA[N][1] = NEWZ
                                for M in range(2, NROW + 2):
                                    SCHEMA[N][M] = TEMPX[M - 1]
                    if NDISV >= 2:
                        REPEAT[MEMPLC[NRELV + 1]][MEMPLC[NRELV + 2]] = 1

                    DE = NEWZ - OLDZ
                    if DE < DZBEST:
                        if (MEM[MEMPLC[NRELV + 1]][MEMPLC[NRELV + 2]] > 0) and \
                           (MEM[MEMPLC[NRELV + 1]][MEMPLC[NRELV + 2]] + LISTL > L):
                            MEMFLAG = 1

                        if (L > MEMLIM) and ((L % 5) == 0):
                            LISTL -= 1

                        if MEMFLAG == 1:
                            if NEWZ < BSTZ:
                                ASPCNT += 1
                                CURBST = NEWZ
                                DZBEST = DE
                                BESTPOS = J
                                BESTINDX = K
                            else:
                                STCNT += 1
                        else:
                            DZBEST = DE
                            CURBST = NEWZ
                            BESTPOS = J
                            BESTINDX = K

        INDEX[BESTPOS] = BESTINDX
        if NDISV >= 2:
            MEM[INDEX[NRELV + 1]][INDEX[NRELV + 2]] = L

        DESVAR[BESTPOS] = XX[BESTPOS][BESTINDX]
        CONVIO, DEVF = OBJEC(
            0.0, 0.0, IPATH, NROW, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA
        )
        CURBST = 100.0 * CONVIO if CONVIO > 0.005 else DEVF

        OLDZ = CURBST
        if CURBST < BSTZ:
            BSTZ = CURBST
            ITBST = L
            for M in range(1, NROW + 1):
                BESTX[M] = DESVAR[M]

    for J in range(1, NROW + 1):
        DESVAR[J] = BESTX[J]

    return BESTINDX, FEASFL, BSTZ, ITBST, STCNT, ASPCNT


def DISCRT(
    NDITER, DESVAR, NDESV, NRELV, NDISV,
    XX, NVALS, IPATH, NNLTOT, NOUT,
    NNLCON, NNLGOA, DFNCOF, NMPRI, INDEX,
):
    # Parameters from Fortran
    NN = 1
    MEMLIM = 8
    STMEM = 22
    LTMEM = 30
    MAXIT = 50
    NUMBST = 10

    STM = _alloc_2d(50, 50, 0)
    LTM = _alloc_2d(50, 50, 0)
    MEM = _alloc_2d(50, 50, 0)
    MEMPLC = [0] * (NDESV + 1)
    DFLAG = _alloc_2d(NDESV, 50, 0)
    DFLAG2 = _alloc_2d(NDESV, 50, 0)
    REPEAT = _alloc_2d(50, 50, 0)

    TEMPX = [0.0] * (NDESV + 1)
    BESTX = [0.0] * (NDESV + 1)
    SCHEMA = [[0.0] * (NDESV + 2) for _ in range(NUMBST + 1)]

    for i in range(1, NDESV + 1):
        TEMPX[i] = DESVAR[i]
        BESTX[i] = DESVAR[i]

    FEASFL = 0
    CONVIO, DEVFUN = OBJEC(
        0.0, 0.0, IPATH, NDESV, DESVAR, DFNCOF, NMPRI, NNLTOT, NNLCON, NNLGOA
    )
    STARTOBJ = DEVFUN
    STARTCON = CONVIO

    BESTOBJ = STARTOBJ
    BESTINDX = INDEX[NRELV + 1] if NDISV > 0 else 1

    for _ in range(1, NN + 1):
        for K in range(1, 51):
            for L in range(1, 51):
                MEM[K][L] = 0
                REPEAT[K][L] = 0

        if NDITER == 1:
            for K in range(1, NUMBST + 1):
                SCHEMA[K][1] = 1000.0

        for N in range(NRELV + 1, NRELV + NDISV + 1):
            for K in range(1, NVALS[N] + 1):
                DFLAG[N][K] = 0
                DFLAG2[N][K] = 0

        BESTINDX, FEASFL, BESTOBJ, _, _, _ = LOCL(
            NDESV, NRELV, NDISV, NVALS, STARTOBJ, STARTCON,
            DESVAR, XX, BESTINDX, INDEX, MAXIT, STMEM, LTMEM,
            STM, LTM, MEM, DFLAG, DFLAG2, TEMPX, BESTX, BESTOBJ,
            MEMPLC, NUMBST, SCHEMA, REPEAT, DFNCOF,
            NMPRI, NNLTOT, NNLCON, NNLGOA, IPATH, FEASFL, MEMLIM
        )

    return DESVAR, BESTX, BESTOBJ



