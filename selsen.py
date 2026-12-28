"""
C+
C***********************************************************************
C
C Subroutine SELSEN
C
C Purpose: Selection sensitivity/energy-style supporting calculations.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List


def _w(unit, msg):
    if hasattr(unit, "write"):
        unit.write(msg)
    else:
        print(msg, end="")


def _intmul(c1: complex, c2: complex) -> complex:
    # Interval product [a,b]*[c,d] -> [min(ac,ad,bc,bd), max(ac,ad,bc,bd)].
    a, b = c1.real, c1.imag
    c, d = c2.real, c2.imag
    vals = [a * c, a * d, b * c, b * d]
    return complex(min(vals), max(vals))


def _b1(v: List, n: int):
    return 1 if len(v) >= n + 1 else 0


def _b2(m: List[List[float]], nr: int, nc: int):
    rb = 1 if len(m) >= nr + 1 else 0
    cb = 1 if len(m[rb]) >= nc + 1 else 0
    return rb, cb


def SELSEN(nalt, nattrb, nuout, ialtrk, ratnm, delrat, rimpnm, delrmp, smerit, delmfv, irkmax, irkmin, idaltn):
    """Converted from: SUBROUTINE SELSEN (NALT, NATTRB, NUOUT, IALTRK, RATNM, DELRAT, RIMPNM, DELRMP, SMERIT, DELMFV, IRKMAX, IRKMIN, IDALTN)"""
    ib = _b1(ialtrk, nalt)
    db = _b1(delrat, nattrb)
    wb = _b1(rimpnm, nattrb)
    sb = _b1(smerit, nalt)
    fb = _b1(delmfv, nalt)
    x1 = _b1(irkmax, nalt)
    x2 = _b1(irkmin, nalt)
    nb = _b1(idaltn, nalt)
    rb, rc = _b2(ratnm, nalt, nattrb)

    crimp = [0j] * (nattrb + 1)
    cratnm = [[0j] * (nattrb + 1) for _ in range(nalt + 1)]
    cmerit = [0j] * (nalt + 1)

    fac1 = 1.0 - 0.01 * delrmp
    fac2 = 1.0 + 0.01 * delrmp
    for j in range(1, nattrb + 1):
        w = rimpnm[j if wb else j - 1]
        crimp[j] = complex(w * fac1, w * fac2)

    for j in range(1, nattrb + 1):
        f1 = 1.0 - 0.01 * delrat[j if db else j - 1]
        f2 = 1.0 + 0.01 * delrat[j if db else j - 1]
        for i in range(1, nalt + 1):
            v = ratnm[i if rb else i - 1][j if rc else j - 1]
            cratnm[i][j] = complex(v * f1, v * f2)

    # Track global interval envelope before final normalization.
    rmin, rmax = 0.0, 1.0
    for i in range(1, nalt + 1):
        c = 0j
        for j in range(1, nattrb + 1):
            c += _intmul(cratnm[i][j], crimp[j])
        cmerit[i] = c
        rmin = min(rmin, c.real)
        rmax = max(rmax, c.imag)

    adiff = rmax - rmin
    if abs(adiff) <= 1.0e-30:
        adiff = 1.0

    for i in range(1, nalt + 1):
        a1 = (cmerit[i].real - rmin) / adiff
        a2 = (cmerit[i].imag - rmin) / adiff
        cmerit[i] = complex(a1, a2)
        # Convert interval [low, high] to center +/- half-width.
        smerit[i if sb else i - 1] = 0.5 * (a2 + a1)
        delmfv[i if fb else i - 1] = 0.5 * (a2 - a1)

    for i in range(1, nalt + 1):
        irank = 1
        am2 = cmerit[i].imag
        for k in range(1, nalt + 1):
            if i == k:
                continue
            if cmerit[k].real > am2:
                irank += 1
        irkmax[i if x1 else i - 1] = irank

    for i in range(1, nalt + 1):
        irank = 1
        am1 = cmerit[i].real
        for k in range(1, nalt + 1):
            if i == k:
                continue
            if cmerit[k].imag > am1:
                irank += 1
        irkmin[i if x2 else i - 1] = irank

    _w(nuout, "\n* SENSITIVITY ANALYSIS\n")
    _w(nuout, "ALTERNATIVE    RANK RANGE    SCALED MERIT +/- DELTA\n")
    for j in range(1, nalt + 1):
        i = ialtrk[j if ib else j - 1]
        nm = idaltn[i if nb else i - 1]
        rmax_i = irkmax[i if x1 else i - 1]
        rmin_i = irkmin[i if x2 else i - 1]
        sm = smerit[i if sb else i - 1]
        dm = delmfv[i if fb else i - 1]
        if rmin_i != rmax_i:
            rtxt = f"{rmax_i} to {rmin_i}"
        else:
            rtxt = f"{rmax_i}"
        _w(nuout, f"{nm:>6} {rtxt:>12} {sm:12.6g} +- {dm:12.6g}\n")

    _w(nuout, "\nBAR GRAPH (X = uncertainty interval)\n")
    for j in range(1, nalt + 1):
        i = ialtrk[j if ib else j - 1]
        nm = idaltn[i if nb else i - 1]
        bar = CGRAPH(smerit[i if sb else i - 1], delmfv[i if fb else i - 1], ["."] * 50)
        _w(nuout, f"{nm:>6} {''.join(bar)}\n")

    return smerit, delmfv, irkmax, irkmin

def CGRAPH(x, dx, bargph):
    """Converted from: SUBROUTINE CGRAPH (X, DX, BARGPH)"""
    j1 = int((x - dx) * 50.0 + 0.5)
    j2 = int((x + dx) * 50.0 + 0.5)
    if j1 < 1:
        j1 = 1
    if j2 > 50:
        j2 = 50
    for k in range(1, 51):
        bargph[k - 1] = "X" if (k >= j1 and k <= j2) else "."
    return bargph


def INTMUL(c1: complex, c2: complex) -> complex:
    """Fortran-style helper alias."""
    return _intmul(c1, c2)


