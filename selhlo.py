"""
C+
C***********************************************************************
C
C Subroutine SELHLO
C
C Purpose: Selection high/low bound handling and candidate updates.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from seldat import RNKWGT


def SELHLO(nuout, nattrb, npairs, kone, ktwo, idattb, rimpnm, fatal):
    """Converted from: SUBROUTINE SELHLO (NUOUT, NATTRB, NPAIRS, KONE, KTWO, IDATTB, RIMPNM, FATAL)"""
    def _name(idx):
        if len(idattb) >= nattrb + 1:
            return str(idattb[idx])
        return str(idattb[idx - 1])

    def _w(msg):
        if hasattr(nuout, "write"):
            nuout.write(msg)
        else:
            try:
                print(msg, end="")
            except Exception:
                pass

    jmax = (nattrb * (nattrb - 1)) // 2
    fatal = False
    if npairs < jmax:
        _w(" W ** All pairs have not been specified\n")
    if npairs > jmax:
        _w(f" E ** Maximum number of possible pairs = {jmax:6d}\n"
           f"                              Specified = {npairs:6d}\n")
        return rimpnm, True

    kbase = 1 if len(kone) >= npairs + 1 else 0
    tbase = 1 if len(ktwo) >= npairs + 1 else 0
    kmat = [[0] * (nattrb + 1) for _ in range(nattrb + 1)]

    _w("\n   User specified comparisons\n")
    _w("   -----------------------------------\n")

    for i in range(1, npairs + 1):
        j = int(kone[i if kbase else i - 1])
        k = int(ktwo[i if tbase else i - 1])
        if 1 <= j <= nattrb and 1 <= k <= nattrb:
            kmat[j][k] = 1
            _w(f"   {_name(j):6s} is preferred over {_name(k):6s}\n")

    jrank = [0] * (nattrb + 1)
    for j in range(1, nattrb + 1):
        ksum = 0
        for k in range(1, nattrb + 1):
            ksum += kmat[j][k]
        jrank[j] = ksum + 1

    RNKWGT(nattrb, jrank, rimpnm)
    return rimpnm, fatal

