"""
C+
C***********************************************************************
C
C Subroutine SELPRT
C
C Purpose: Selection module output/summary print routines.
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


def SELPRT(nalt, nattrb, nuout, nupst, ialtrk, jatprf, amerit, attbnd, rating, ratnm, rimpnm, idaltn, idattb, ptitle, lselpp):
    """Converted from: SUBROUTINE SELPRT (NALT, NATTRB, NUOUT, NUPST, IALTRK, JATPRF, AMERIT, ATTBND, RATING, RATNM, RIMPNM, IDALTN, IDATTB, PTITLE, LSELPP)"""
    ib = _b1(ialtrk, nalt)
    jb = _b1(jatprf, nattrb)
    wb = _b1(rimpnm, nattrb)
    ab = _b1(amerit, nalt)
    nb1 = _b1(idaltn, nalt)
    nb2 = _b1(idattb, nattrb)
    rr, rc = _b2(rating, nalt, nattrb)
    nr, nc = _b2(ratnm, nalt, nattrb)

    if len(attbnd) >= 3:
        bl, bh = 1, 2
    else:
        bl, bh = 0, 1
    bc = 1 if len(attbnd[bl]) >= nattrb + 1 else 0

    t1 = ptitle[0] if len(ptitle) > 0 else ""
    t2 = ptitle[1] if len(ptitle) > 1 else ""
    _w(nuout, "\n                       A    S E L E C T I O N    D S P\n")
    _w(nuout, "                       ===============================\n\n")
    _w(nuout, f"{t1}\n{t2}\n")
    if lselpp:
        _w(nupst, f"{t1}\n{t2}\n")

    idpref = [""] * (nattrb + 1)
    for j in range(1, nattrb + 1):
        idpref[j] = "high" if jatprf[j if jb else j - 1] == 1 else "low"

    _w(nuout, "\n\n  * ATTRIBUTE DATA\n  ================\n")
    if lselpp:
        _w(nupst, "\n* ATTRIBUTE DATA\n")
    SELPR1(nattrb, nuout)

    for kstart in range(1, nattrb + 1, 4):
        kstop = min(nattrb, kstart + 3)
        names = [str(idattb[j if nb2 else j - 1])[:6] for j in range(kstart, kstop + 1)]
        _w(nuout, "\n  ATTRIBUTE    " + " ".join(f"{x:>12}" for x in names) + "\n")
        _w(nuout, "  " + "-" * (14 + 13 * len(names)) + "\n")
        row = ["PREFERENCE"] + [idpref[j] for j in range(kstart, kstop + 1)]
        _w(nuout, f"  {row[0]:<10} " + " ".join(f"{x:>12}" for x in row[1:]) + "\n")
        row = ["IMPORTANCE"] + [f"{rimpnm[j if wb else j - 1]:.6g}" for j in range(kstart, kstop + 1)]
        _w(nuout, f"  {row[0]:<10} " + " ".join(f"{x:>12}" for x in row[1:]) + "\n")
        row = ["LOWER BND"] + [f"{attbnd[bl][j if bc else j - 1]:.6g}" for j in range(kstart, kstop + 1)]
        _w(nuout, f"  {row[0]:<10} " + " ".join(f"{x:>12}" for x in row[1:]) + "\n")
        row = ["UPPER BND"] + [f"{attbnd[bh][j if bc else j - 1]:.6g}" for j in range(kstart, kstop + 1)]
        _w(nuout, f"  {row[0]:<10} " + " ".join(f"{x:>12}" for x in row[1:]) + "\n")
        if lselpp:
            _w(nupst, "ATTRIBUTE\t" + "\t".join(names) + "\n")
            _w(nupst, "PREFERENCE\t" + "\t".join(idpref[j] for j in range(kstart, kstop + 1)) + "\n")
            _w(nupst, "IMPORTANCE\t" + "\t".join(f"{rimpnm[j if wb else j - 1]:.6g}" for j in range(kstart, kstop + 1)) + "\n")
            _w(nupst, "LOWER BND\t" + "\t".join(f"{attbnd[bl][j if bc else j - 1]:.6g}" for j in range(kstart, kstop + 1)) + "\n")
            _w(nupst, "UPPER BND\t" + "\t".join(f"{attbnd[bh][j if bc else j - 1]:.6g}" for j in range(kstart, kstop + 1)) + "\n")

    for is_norm in (False, True):
        hdr = "normalized" if is_norm else "raw"
        _w(nuout, f"\n\n  * ATTRIBUTE RATINGS ({hdr})\n")
        if lselpp:
            _w(nupst, f"\n* ATTRIBUTE RATINGS ({hdr})\n")
        SELPR1(nattrb, nuout)

        for kstart in range(1, nattrb + 1, 4):
            kstop = min(nattrb, kstart + 3)
            names = [str(idattb[j if nb2 else j - 1])[:6] for j in range(kstart, kstop + 1)]
            _w(nuout, "\n  ALTERNATIVE  " + " ".join(f"{x:>12}" for x in names) + "\n")
            _w(nuout, "  " + "-" * (14 + 13 * len(names)) + "\n")
            if lselpp:
                _w(nupst, "ALTERNATIVE\t" + "\t".join(names) + "\n")
            for i in range(1, nalt + 1):
                nm = str(idaltn[i if nb1 else i - 1])[:6]
                src = ratnm if is_norm else rating
                vals = [src[i if (nr if is_norm else rr) else i - 1][j if (nc if is_norm else rc) else j - 1] for j in range(kstart, kstop + 1)]
                _w(nuout, f"  {nm:>10} " + " ".join(f"{v:12.6g}" for v in vals) + "\n")
                if lselpp:
                    _w(nupst, f"{nm}\t" + "\t".join(f"{v:.6g}" for v in vals) + "\n")

    best = amerit[ialtrk[1 if ib else 0] if ab else ialtrk[1 if ib else 0] - 1]
    if abs(best) <= 1.0e-30:
        best = 1.0
    _w(nuout, "\n\n* ALTERNATIVE RANKING AND MERIT FUNCTION VALUES\n")
    _w(nuout, "ALT      RANK      MERIT      DIFF(%)\n")
    for rank in range(1, nalt + 1):
        idx = ialtrk[rank if ib else rank - 1]
        merit = amerit[idx if ab else idx - 1]
        diff = 100.0 * (best - merit) / best
        nm = idaltn[idx if nb1 else idx - 1]
        _w(nuout, f"{nm:>6} {rank:8d} {merit:12.6g} {diff:12.6g}\n")

    if lselpp:
        _w(nupst, "* ALTERNATIVE RANKING AND MERIT FUNCTION VALUES\n")
        _w(nupst, "ALTERNATIVE\tRANK\tMERIT-FN\tDIFFERENCE\n")
        for rank in range(1, nalt + 1):
            idx = ialtrk[rank if ib else rank - 1]
            merit = amerit[idx if ab else idx - 1]
            diff = 100.0 * (best - merit) / best
            nm = idaltn[idx if nb1 else idx - 1]
            _w(nupst, f"{nm}\t{rank}\t{merit:.6g}\t{diff:.6g}\n")

    return ialtrk, amerit

def SELPR1(nattrb, nuout):
    """Converted from: SUBROUTINE SELPR1 (NATTRB, NUOUT)"""
    if nattrb >= 4:
        _w(nuout, "+--------------+-----------------------------------------------------------+\n")
    elif nattrb == 3:
        _w(nuout, "+--------------+--------------------------------------------+\n")
    elif nattrb == 2:
        _w(nuout, "+--------------+-----------------------------+\n")
    else:
        _w(nuout, "+--------------+--------------+\n")
    return
