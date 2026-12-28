"""
C+
C***********************************************************************
C
C Subroutine SELCAL
C
C Purpose: Selection-model calculations for discrete/boolean variables.
C
C***********************************************************************
C-
"""
from __future__ import annotations


def _base_1d(arr, n):
    return 1 if len(arr) >= n + 1 else 0


def _base_2d(arr, nr, nc):
    rb = 1 if len(arr) >= nr + 1 else 0
    sample_row = arr[rb] if len(arr) > rb else []
    cb = 1 if len(sample_row) >= nc + 1 else 0
    return rb, cb


def SELCAL(nalt, nattrb, jatprf, attbnd, rating, rimpnm, ialtrk, amerit, ratnm):
    """Converted from: SUBROUTINE SELCAL (NALT, NATTRB, JATPRF, ATTBND, RATING, RIMPNM, IALTRK, AMERIT, RATNM)"""
    jbase = _base_1d(jatprf, nattrb)
    wbase = _base_1d(rimpnm, nattrb)
    abase = _base_1d(amerit, nalt)
    ibase = _base_1d(ialtrk, nalt)
    rr, rc = _base_2d(rating, nalt, nattrb)
    nr, nc = _base_2d(ratnm, nalt, nattrb)

    # ATTBND is always 2 x NATTRB in Fortran; keep row index semantic.
    if len(attbnd) >= 3:
        brow_lo = 1
        brow_hi = 2
    else:
        brow_lo = 0
        brow_hi = 1
    bcol = 1 if len(attbnd[brow_lo]) >= nattrb + 1 else 0

    amdum = [0.0] * (nalt + 1)
    for j in range(1, nattrb + 1):
        amin = attbnd[brow_lo][j if bcol else j - 1]
        amax = attbnd[brow_hi][j if bcol else j - 1]

        if amin == amax:
            amin = rating[1 if rr else 0][j if rc else j - 1]
            amax = amin
            for i in range(2, nalt + 1):
                rv = rating[i if rr else i - 1][j if rc else j - 1]
                if rv < amin:
                    amin = rv
                if rv > amax:
                    amax = rv
            diff = amax - amin
        else:
            diff = amax - amin

        if abs(diff) <= 1.0e-30:
            diff = 1.0

        pref = jatprf[j if jbase else j - 1]
        for i in range(1, nalt + 1):
            rv = rating[i if rr else i - 1][j if rc else j - 1]
            val = (rv - amin) / diff
            if pref == -1:
                val = 1.0 - val
            ratnm[i if nr else i - 1][j if nc else j - 1] = val

    for i in range(1, nalt + 1):
        merit = 0.0
        for j in range(1, nattrb + 1):
            merit += rimpnm[j if wbase else j - 1] * ratnm[i if nr else i - 1][j if nc else j - 1]
        amerit[i if abase else i - 1] = merit
        ialtrk[i if ibase else i - 1] = i
        amdum[i] = merit

    # Insertion sort in descending merit order (same intent as Fortran PIKSR2 variant).
    for i in range(2, nalt + 1):
        iaval = ialtrk[i if ibase else i - 1]
        amval = amdum[i]
        k = i - 1
        while k >= 1 and amdum[k] < amval:
            ialtrk[k + 1 if ibase else k] = ialtrk[k if ibase else k - 1]
            amdum[k + 1] = amdum[k]
            k -= 1
        ialtrk[k + 1 if ibase else k] = iaval
        amdum[k + 1] = amval

    return ialtrk, amerit, ratnm


