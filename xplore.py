"""
C+
C***********************************************************************
C
C Subroutine XPLORE
C
C Purpose: Design-space exploration and random/targeted point search.
C
C***********************************************************************
C-
"""

from __future__ import annotations


# COMMON/SRCH/ equivalent for PTSRCH/ZSRCH state
_SRCH_IP = 0
_SRCH_IW = [0] * 10   # 1-based(1..9)
_SRCH_M = [0] * 1024
_SRCH_IFF = 0

# COMMON/RANCOM/ equivalent for SRAN state
_RAN_IFF = 0
_RAN_ISEED = 0
_RAN_IR = [0] * 98  # 1-based(1..97)


def XPLORE(
    IGSEED, NDESV, NLINCO, NLINGO, NMPRI, NNLINQ,
    NNLCON, NNLGOA, NPTBST, NPTGEN, NUOUT, NUPTS,
    IADCON, IGENFX, LISIGN,
    COFLIN, DFNCOF, RHSLIN, VBOUNS, VILCN,
    LPRGEN, LVCOF, IDDESV, PTITLE,
    DESVAR,
    DFCALC, COPYTX, EXPTAB, LEXSML, MKNAME,
    write_nuout=None, write_nupts=None,
):
    def wout(msg):
        if write_nuout is not None:
            write_nuout(NUOUT, msg)

    def wpts(msg):
        if write_nupts is not None:
            write_nupts(NUPTS, msg)

    # 1.0 Initializations
    nvar = 0
    for j in range(1, NDESV + 1):
        if IGENFX[j] == 0:
            nvar += 1

    if NPTGEN < (2 ** max(0, nvar)):
        igmeth = 1
        wout(" Points generated randomly\n\n")
        wpts(" Points generated randomly\n\n")
    else:
        igmeth = 2
        wout(" Points generated using search algorithm\n\n")
        wpts(" Points generated using search algorithm\n\n")

    istore = 0
    ifeas = 0
    iviol = [0] * 22  # 1..21

    if len(PTITLE) > 1:
        wpts(f" {PTITLE[1]}\n")
    if len(PTITLE) > 2:
        wpts(f" {PTITLE[2]}\n")
    wpts("\n")
    wout("\n\n\n O U T P U T   F R O M   M O D U L E   X P L O R E\n"
         " *************************************************\n")
    wpts("\n\n\n O U T P U T   F R O M   M O D U L E   X P L O R E\n"
         " *************************************************\n")

    svect = [0.0] * (NDESV + 1)
    xvect = [0.0] * (NDESV + 1)
    zvect = [0.0] * (NMPRI + 2)
    zbest = [0.0] * (NMPRI + 2)
    zworst = [0.0] * (NMPRI + 2)

    xmat = [[0.0] * (max(1, NPTBST) + 1) for _ in range(NDESV + 1)]
    zmat = [[0.0] * (max(1, NPTBST) + 1) for _ in range(NMPRI + 2)]

    ibest = 1
    iworst = 1

    # 2.0 Generate points/evaluate/store summary
    for i in range(1, NPTGEN + 1):
        if igmeth == 1:
            PTRAND(IGSEED, nvar, svect)
        else:
            PTSRCH(nvar, NPTGEN, svect)

        jvar = 0
        for j in range(1, NDESV + 1):
            if IGENFX[j] == 0:
                jvar += 1
                xvect[j] = svect[jvar] * (VBOUNS[2][j] - VBOUNS[1][j]) + VBOUNS[1][j]
            else:
                xvect[j] = DESVAR[j]

        condev, devfun, _, _ = DFCALC(
            NUOUT, 1, NDESV, NMPRI,
            NLINCO, NLINGO, NNLINQ, NNLCON, NNLGOA,
            IADCON, LISIGN, False, False, LVCOF,
            COFLIN, RHSLIN, xvect, DFNCOF, VILCN,
        )

        zvect[1] = condev
        for j in range(1, NMPRI + 1):
            zvect[1 + j] = devfun[j]

        iloc = 0
        if istore < NPTBST:
            istore += 1
            iloc = istore
            if istore == 1:
                ibest = 1
                iworst = 1
                COPYTX(NMPRI + 1, zbest, zvect)
                COPYTX(NMPRI + 1, zworst, zvect)
            else:
                if LEXSML(NMPRI + 1, zvect, zbest):
                    ibest = iloc
                    COPYTX(NMPRI + 1, zbest, zvect)
                if LEXSML(NMPRI + 1, zworst, zvect):
                    iworst = iloc
                    COPYTX(NMPRI + 1, zworst, zvect)
        else:
            if LEXSML(NMPRI + 1, zworst, zvect):
                iloc = 0
            else:
                iloc = iworst
                if LEXSML(NMPRI + 1, zvect, zbest):
                    ibest = iloc
                    COPYTX(NMPRI + 1, zbest, zvect)

        if iloc > 0:
            for j in range(1, NDESV + 1):
                xmat[j][iloc] = xvect[j]
            for j in range(1, NMPRI + 2):
                zmat[j][iloc] = zvect[j]

        if istore == NPTBST and NPTBST > 1 and iloc > 0:
            iworst = 1
            for j in range(1, NMPRI + 2):
                zworst[j] = zmat[j][1]
            for k in range(2, NPTBST + 1):
                for j in range(1, NMPRI + 2):
                    zvect[j] = zmat[j][k]
                if LEXSML(NMPRI + 1, zworst, zvect):
                    iworst = k
                    COPYTX(NMPRI + 1, zworst, zvect)

        if condev == 0.0:
            ifeas += 1
        else:
            if condev > 20.0:
                iviol[21] += 1
            else:
                jj = int(condev) + 1
                if jj < 1:
                    jj = 1
                if jj > 21:
                    jj = 21
                iviol[jj] += 1

    # 3.0 Print best and summary; return best in DESVAR
    wout("\n ====================================\n B E S T   CANDIDATE  STARTING  POINT\n\n ====================================\n\n")
    wpts("\n ====================================\n B E S T   CANDIDATE  STARTING  POINT\n\n ====================================\n\n")

    if istore <= 0:
        # fallback: keep DESVAR unchanged
        return DESVAR

    for j in range(1, NDESV + 1):
        DESVAR[j] = xmat[j][ibest]
    condev = zmat[1][ibest]
    devfun = [0.0] * (NMPRI + 1)
    for j in range(1, NMPRI + 1):
        devfun[j] = zmat[1 + j][ibest]

    PRPNT(NDESV, NMPRI, NUOUT, condev, devfun, VBOUNS, DESVAR, IDDESV, write_fn=write_nuout)
    PRPNT(NDESV, NMPRI, NUPTS, condev, devfun, VBOUNS, DESVAR, IDDESV, write_fn=write_nupts)

    wsum = []
    wsum.append(" SUMMARY OF GENERATED POINTS\n")
    wsum.append(" ---------------------------\n\n")
    wsum.append(f" F E A S I B L E   P O I N T S       : {ifeas:6d}\n\n")
    for j in range(1, 21):
        lo = j - 1
        hi = j
        wsum.append(f" {lo:2d}.0 =< Constraint Violation < {hi:2d}.0 : {iviol[j]:6d}\n")
    wsum.append(f" 20.0 =< Constraint Violation        : {iviol[21]:6d}\n")
    wsum.append(f"                                       ------\n")
    wsum.append(f"                                       {NPTGEN:6d}\n\n\n")
    txt = "".join(wsum)
    wout(txt)
    wpts(txt)

    if LPRGEN:
        for i in range(1, NPTBST + 1):
            for j in range(1, NDESV + 1):
                xvect[j] = xmat[j][i]
            condev = zmat[1][i]
            devfun = [0.0] * (NMPRI + 1)
            for j in range(1, NMPRI + 1):
                devfun[j] = zmat[1 + j][i]
            wout(f" CANDIDATE POINT NUMBER : {i:4d} of {NPTBST:4d}\n"
                 " =====================================\n")
            PRPNT(NDESV, NMPRI, NUOUT, condev, devfun, VBOUNS, xvect, IDDESV, write_fn=write_nuout)

    title = "* DESIGN VARIABLES"
    EXPTAB(NUPTS, NDESV, NDESV, NPTBST, NPTBST, xmat, title, IDDESV, write_fn=write_nupts)

    iddfun = [""] * (NMPRI + 2)
    iddfun[1] = "CONDEV"
    for j in range(2, NMPRI + 2):
        iddfun[j] = MKNAME("PLEV", j - 1)
    title = "* CONSTRAINT VIOLATION AND DEVIATION FUNCTION"
    EXPTAB(NUPTS, NMPRI + 1, NMPRI + 1, NPTBST, NPTBST, zmat, title, iddfun, write_fn=write_nupts)

    return DESVAR


def PRPNT(NDESV, NMPRI, NUOUT, CONDEV, DEVFUN, VBOUNS, XVECT, IDDESV, write_fn=None):
    def _w(msg):
        if write_fn is not None:
            write_fn(NUOUT, msg)

    _w(" SYSVAR   : Design variable information\n")
    for j in range(1, NDESV + 1):
        nm = IDDESV[j] if j < len(IDDESV) else f"X{j}"
        _w(f"   {str(nm)[:6]:<6}{j:3d} {VBOUNS[1][j]:12.6g}{VBOUNS[2][j]:12.6g}{XVECT[j]:12.6g}\n")

    if CONDEV != 0:
        _w("\n ** - Current Point is INFEASIBLE\n"
           f"      Constraint Violation Value = {CONDEV:12.6g}\n")
    else:
        _w("\n ** - Current Point is FEASIBLE\n")

    for j in range(1, NMPRI + 1):
        _w(f"      Priority Level{j:3d} = {DEVFUN[j]:12.6g}\n")
    _w(" ----------------------------------------------\n\n\n")


def PTSRCH(NVAR, NPTGEN, SVECT):
    global _SRCH_IP, _SRCH_IW, _SRCH_M, _SRCH_IFF

    if _SRCH_IFF == 0:
        _SRCH_IFF = 1
        _SRCH_IP = 0

    xmin = [0.0] * (NVAR + 1)
    xmax = [0.0] * (NVAR + 1)
    for j in range(1, NVAR + 1):
        xmin[j] = 0.0
        xmax[j] = 1.0

    s, _SRCH_IP, _SRCH_M, _SRCH_IW, _ = ZSRCH(xmin, xmax, NVAR, NPTGEN, _SRCH_IP, SVECT, _SRCH_M, _SRCH_IW)
    for j in range(1, NVAR + 1):
        SVECT[j] = s[j]

    return SVECT


def ZSRCH(A, B, N, K, IP, S, M, IW):
    # direct Python translation of FORTRAN ZSRCH
    IER = 0

    if IP <= 0:
        e = 1.0 / N
        rk = float(K)
        j = int(rk ** e)
        jp1 = j + 1
        if (jp1 ** N) <= K:
            j = jp1
        jp1 = j + 1

        l1 = 0
        for l in range(1, N + 1):
            l1 = l
            if (j ** (N - l)) * (jp1 ** l) > K:
                break
        l1 = l1 - 1
        nml1 = N - l1
        l2 = K - (j ** nml1) * (jp1 ** l1)

        i1 = (j ** (nml1 - 1)) * (jp1 ** l1)
        if l2 == 0 and l1 > 0:
            i1 = (j * i1) // jp1

        i2 = 0
        njp1 = nml1
        if l2 == 0:
            njp1 = nml1 + 1
        ms = 0
        ns = min(N, njp1)

        jg = jp1
        if ns == N:
            jg = j

        if l2 == 0:
            l2 = i1
        IP = 1
    else:
        j = IW[1]
        l1 = IW[2]
        l2 = IW[3]
        i1 = IW[4]
        i2 = IW[5]
        njp1 = IW[6]
        ms = IW[7]
        ns = IW[8]
        jg = IW[9]
        jp1 = j + 1
        nml1 = N - l1

    while True:
        i2 = (i2 % i1) + 1

        if i2 <= 1:
            for i in range(1, N + 1):
                M[i] = 1
            ms += 1
            jm = j
            if l1 > 0 or l2 > 0:
                jm = jp1
            if ms > jm:
                IP = 0
                IER = 129
                return S, IP, M, IW, IER
            M[ns] = ms
        else:
            jm = j
            for i in range(1, N + 1):
                if i == njp1:
                    jm = jp1
                M[i] = (M[i] % jm) + 1

            if (i2 % jg) == 1:
                if ns != N:
                    for i in range(1, ns + 1):
                        M[i] = M[i] - 1
                        if M[i] == 0:
                            M[i] = j
                    M[ns] = ms

                jm = j
                advanced = False
                for i in range(1, N + 1):
                    if i == ns:
                        jm = jp1
                        continue
                    M[i] = (M[i] % jm) + 1
                    if M[i] > 1:
                        advanced = True
                        break
                if not advanced:
                    IP = 0
                    IER = 129
                    return S, IP, M, IW, IER

        if not (i2 > l2 and M[ns] == jp1):
            break

    c = 0.0
    nchalf = nml1 + 1
    if i2 <= l2:
        nchalf = njp1
    rjp1 = 1.0 / jp1

    for i in range(1, N + 1):
        if i == nchalf:
            c = 0.5
        rmi = float(M[i])
        S[i] = A[i] + (rmi - c) * (B[i] - A[i]) * rjp1

    IW[1] = j
    IW[2] = l1
    IW[3] = l2
    IW[4] = i1
    IW[5] = i2
    IW[6] = njp1
    IW[7] = ms
    IW[8] = ns
    IW[9] = jg

    return S, IP, M, IW, IER


def PTRAND(ISEED, NVAR, VRAN):
    for j in range(1, NVAR + 1):
        VRAN[j] = SRAN(ISEED)

    return VRAN


def SRAN(IDUMS):
    """Fortran SRAN pseudo-random number in [0,1)."""
    global _RAN_IFF, _RAN_ISEED, _RAN_IR

    M = 11979
    IA = 430
    IC = 2531
    RM = 1.0 / M

    idums = int(IDUMS)

    # Initialization (first call or explicit negative seed)
    if (_RAN_IFF == 0) or (idums < 0):
        _RAN_IFF = 1
        if idums < 0:
            idums = -idums
        if idums > IC:
            idums = 1111
        idums = (IC - idums) % M

        # Warming up
        idums = (IA * idums + IC) % M
        idums = (IA * idums + IC) % M
        idums = (IA * idums + IC) % M

        # Load shuffle deck
        for j in range(1, 98):
            idums = (IA * idums + IC) % M
            _RAN_IR[j] = idums

        idums = (IA * idums + IC) % M
        _RAN_ISEED = idums

    # Normal execution
    j = 1 + (97 * _RAN_ISEED) // M
    if j < 1 or j > 97:
        j = 1
    idums = _RAN_IR[j]
    out = idums * RM
    _RAN_ISEED = (IA * idums + IC) % M
    _RAN_IR[j] = (IA * _RAN_ISEED + IC) % M
    return out
