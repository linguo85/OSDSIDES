"""
C+
C***********************************************************************
C
C Subroutine SELDAT
C
C Purpose: Read/hold selection-related input data structures.
C
C***********************************************************************
C-
"""
from __future__ import annotations


def SELDAT(nuinp, nuout, ptitle, nalt, nattrb, idaltn, idattb, attbnd, jatprf, rimpnm, rating, delrat, delrmp, lsnsit, lselpp, fatal):
    """Converted from: SUBROUTINE SELDAT (NUINP, NUOUT, PTITLE, NALT, NATTRB, IDALTN, IDATTB, ATTBND, JATPRF, RIMPNM, RATING, DELRAT, DELRMP, LSNSIT, LSELPP, FATAL)"""
    # Lightweight compatibility implementation:
    # use incoming arrays as-is and normalize relative importance if needed.
    nb = 1 if len(rimpnm) >= nattrb + 1 else 0
    s = 0.0
    for j in range(1, nattrb + 1):
        s += abs(float(rimpnm[j if nb else j - 1]))
    if s <= 1.0e-30 and nattrb > 0:
        for j in range(1, nattrb + 1):
            rimpnm[j if nb else j - 1] = 1.0 / nattrb
    elif s > 0.0:
        for j in range(1, nattrb + 1):
            rimpnm[j if nb else j - 1] = float(rimpnm[j if nb else j - 1]) / s
    return (
        ptitle,
        nalt,
        nattrb,
        idaltn,
        idattb,
        attbnd,
        jatprf,
        rimpnm,
        rating,
        delrat,
        delrmp,
        lsnsit,
        lselpp,
        fatal,
    )

def RNKWGT(n, jrank, wgt):
    """Converted from: SUBROUTINE RNKWGT (N, JRANK, WGT)"""
    jbase = 1 if len(jrank) >= n + 1 else 0
    wbase = 1 if len(wgt) >= n + 1 else 0

    s = 0.0
    for k in range(1, n + 1):
        s += float(jrank[k if jbase else k - 1])

    if abs(s) <= 1.0e-30:
        s = 1.0

    for k in range(1, n + 1):
        wgt[k if wbase else k - 1] = float(jrank[k if jbase else k - 1]) / s

    return wgt


