"""
C+
C***********************************************************************
C
C Subroutine PRPPIF
C
C Purpose: Write postprocessor information output records.
C
C***********************************************************************
C-
"""
from __future__ import annotations


def _w(unit, msg):
    if hasattr(unit, "write"):
        unit.write(msg)
    else:
        print(msg, end="")


def _b1(v, n):
    return 1 if len(v) >= n + 1 else 0


def _b2(m, nr, nc):
    rb = 1 if len(m) >= nr + 1 else 0
    cb = 1 if len(m[rb]) >= nc + 1 else 0
    return rb, cb


def PRPPIF(nuppi, ntiter, ndesv, ndevar, nnlinq, nnlequ, nnlgoa, nmpri, condev, desvar, devfun, devvar, gval, rhs, dg, dgtngt, d2gdx2):
    """Converted from: SUBROUTINE PRPPIF (NUPPI, NTITER, NDESV, NDEVAR, NNLINQ, NNLEQU, NNLGOA, NMPRI, CONDEV, DESVAR, DEVFUN, DEVVAR, GVAL, RHS, DG, DGTNGT, D2GDX2)"""
    db = _b1(desvar, ndesv)
    vb = _b1(devvar, ndevar)
    fb = _b1(devfun, nmpri)
    gb = _b1(gval, nnlinq + nnlequ + nnlgoa)
    rb = _b1(rhs, nnlinq + nnlequ + nnlgoa)
    dgr, dgc = _b2(dg, nnlinq + nnlequ + nnlgoa, ndesv)
    tgr, tgc = _b2(dgtngt, nnlinq + nnlequ + nnlgoa, ndesv)
    hgr, hgc = _b2(d2gdx2, nnlinq + nnlequ + nnlgoa, ndesv)

    _w(nuppi, "\n")
    _w(nuppi, f"{ntiter}    = The current iteration number\n\n")
    for i in range(1, ndesv + 1):
        _w(nuppi, f"{desvar[i if db else i - 1]}    = desvar({i})\n")
    for i in range(1, ndevar + 1):
        _w(nuppi, f"{devvar[i if vb else i - 1]}    = devvar({i})\n")
    _w(nuppi, "\n")
    _w(nuppi, f"{condev}    = condev\n")
    for i in range(1, nmpri + 1):
        _w(nuppi, f"{devfun[i if fb else i - 1]}    = devfun({i})\n")

    nnlt = nnlinq + nnlequ + nnlgoa
    if nnlt > 0:
        for i in range(1, nnlt + 1):
            _w(nuppi, f"{gval[i if gb else i - 1]}    = gval({i})\n")
            _w(nuppi, f"{rhs[i if rb else i - 1]}    = rhs({i})\n")
            for j in range(1, ndesv + 1):
                _w(nuppi, f"{dg[i if dgr else i - 1][j if dgc else j - 1]}    = dg({i},{j})\n")
            for j in range(1, ndesv + 1):
                _w(nuppi, f"{d2gdx2[i if hgr else i - 1][j if hgc else j - 1]}    = d2gdx2({i},{j})\n")
            for j in range(1, ndesv + 1):
                _w(nuppi, f"{dgtngt[i if tgr else i - 1][j if tgc else j - 1]}    = dgtngt({i},{j})\n")
    return


