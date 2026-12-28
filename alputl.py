"""
C+
C***********************************************************************
C
C Subroutine ALPUTL
C
C Purpose: Shared utility routines (copy/split/check/read/write helpers).
C
C***********************************************************************
C-
"""

from __future__ import annotations


def COPYTX(N, X, Y):
    for k in range(1, N + 1):
        X[k] = Y[k]
    return X


def copytx(n, x, y):
    return COPYTX(n, x, y)


def IQSIGN(CC):
    # Fortran IQSIGN: GE/>= -> 3, LE/<= -> 1, EQ/== -> 2, else -99
    if CC is None:
        return -99
    s = str(CC).strip()
    if s in ("GE", "ge", ">="):
        return 3
    if s in ("LE", "le", "<="):
        return 1
    if s in ("EQ", "eq", "=="):
        return 2
    return -99


def iqsign(cc):
    jj = IQSIGN(cc)
    if jj == 1:
        return jj, "<="
    if jj == 2:
        return jj, "=="
    if jj == 3:
        return jj, ">="
    return jj, str(cc)


def MKNAME(FIRST, K):
    # Fortran CHARACTER*6 MKNAME(FIRST,K) with K clamped at <=0 -> 999
    pref = str(FIRST)
    try:
        kk = int(K)
    except Exception:
        kk = 0
    if kk <= 0:
        kk = 999

    if kk <= 9:
        last = f"{kk}  "
    elif kk < 99:
        last = f"{kk:02d} "
    else:
        last = f"{kk:03d}"[-3:]

    out = (pref + last)
    return out[:6].ljust(6)


def mkname(first, k):
    return MKNAME(first, k)


def SPLITC(C):
    a = float(C.real)
    if a >= 0.0:
        k = int(a + 0.5)
    else:
        k = int(a - 0.5)
    x = float(C.imag)
    return k, x


def splitc(c):
    return SPLITC(c)


def BLKCHK(NUOUT, BKI):
    if BKI:
        return True, " E ** Block has already been read once."
    return True, ""


def IARFIL(NA, JA, NB, JB):
    # Fortran: for j=1..NB, if j in JA(1..NA) -> JB(j)=0 else running index.
    kont = 0
    for j in range(1, NB + 1):
        inja = 0
        for k in range(1, NA + 1):
            if JA[k] == j:
                inja = 1
        if inja == 1:
            JB[j] = 0
        else:
            kont += 1
            JB[j] = kont
    return JB


def GETNAM(STRNG):
    # Fortran GETNAM semantics: skip leading blanks/tabs, if first nonblank is digit => no name.
    s = str(STRNG)
    if len(s) < 80:
        s = s + " " * (80 - len(s))
    else:
        s = s[:80]

    lnonam = False
    nstart = 1
    for j in range(1, 81):
        ch = s[j - 1]
        if ch == " " or ch == "\t":
            nstart += 1
        else:
            break

    if nstart > 78:
        return "      ", nstart, True

    nstop = nstart
    ch0 = s[nstart - 1]
    if "0" <= ch0 <= "9":
        return "      ", nstop, True

    for j in range(nstart, 81):
        nstop = j
        ch = s[j - 1]
        if ch == " " or ch == "\t":
            break

    if (nstop - nstart) > 6:
        n2 = nstart + 6
    else:
        n2 = nstop

    name = s[nstart - 1:n2]
    return name[:6].ljust(6), nstop, lnonam


def LEXSML(N, ZNEW, ZOLD):
    # Fortran lexicographic compare.
    for j in range(1, N + 1):
        if ZNEW[j] > ZOLD[j]:
            return False
        if ZNEW[j] < ZOLD[j]:
            return True
    return False


def lexsml(n, znew, zold):
    return LEXSML(n, znew, zold)


def LVCEQU(N, XNEW, XOLD, FRAC):
    for j in range(1, N + 1):
        diff = abs(XNEW[j] - XOLD[j])
        if diff > FRAC[j]:
            return False
    return True


def lvcequ(n, xnew, xold, frac):
    return LVCEQU(n, xnew, xold, frac)


def VECSUM(N, X):
    s = 0.0
    for j in range(1, N + 1):
        s += abs(X[j])
    return s


def vecsum(n, x):
    return VECSUM(n, x)


def VECMAX(N, X):
    big = abs(X[1]) if N >= 1 else 0.0
    if N > 1:
        for j in range(2, N + 1):
            val = abs(X[j])
            if val > big:
                big = val
    return big


def vecmax(n, x):
    return VECMAX(n, x)


def EXPTAB(NUEXP, MCOLS, NCOLS, MROWS, NROWS, VALUES, TITLE, CNAME, write_fn=None):
    # Fortran-like export table writer. Prints in chunks of 40 columns.
    _writer = None
    if write_fn is not None:
        argc = getattr(getattr(write_fn, "__code__", None), "co_argcount", None)
        if argc == 1:
            def _writer(msg):
                write_fn(msg)
        else:
            def _writer(msg):
                write_fn(NUEXP, msg)

    def _w(msg):
        if _writer is not None:
            _writer(msg)

    tab = "\t"
    _w(f"{TITLE}\n")

    i = 1
    while i <= NCOLS:
        istop = i + 39
        if istop > NCOLS:
            istop = NCOLS

        hdr = " " * 12
        for j in range(i, istop + 1):
            cname = CNAME[j] if j < len(CNAME) else f"C{j}"
            hdr += f"{tab}   {str(cname)[:6]:<6}   "
        _w(hdr + "\n")

        for k in range(1, NROWS + 1):
            row = f"    {k:4d}    "
            for j in range(i, istop + 1):
                try:
                    v = VALUES[j][k]
                except Exception:
                    v = 0.0
                row += f"{tab}{float(v):12.6g}"
            _w(row + "\n")

        i = istop + 1

    _w("\n")


def exptab(nuexp, mcols, ncols, mrows, nrows, values, title, cname, write_fn=None):
    return EXPTAB(nuexp, mcols, ncols, mrows, nrows, values, title, cname, write_fn=write_fn)
