"""
C+
C***********************************************************************
C
C Subroutine SELCYC
C
C Purpose: Selection-cycle execution logic across candidate sets.
C
C***********************************************************************
C-
"""
from __future__ import annotations


def _in_jfnd(i, nfnd, jfnd):
    for j in range(1, nfnd + 1):
        if jfnd[j] == i:
            return True
    return False


def _dmat_base(dmat, nattrb):
    rb = 1 if len(dmat) >= nattrb + 1 else 0
    cb = 1 if len(dmat[rb]) >= nattrb + 1 else 0
    return rb, cb


def SELCYC(nuout, nattrb, dmat, fatal):
    """Converted from: SUBROUTINE SELCYC (NUOUT, NATTRB, DMAT, FATAL)"""
    rb, cb = _dmat_base(dmat, nattrb)

    kmat = [[0] * (nattrb + 1) for _ in range(nattrb + 1)]
    for j in range(1, nattrb + 1):
        for k in range(1, nattrb + 1):
            v = dmat[j if rb else j - 1][k if cb else k - 1]
            if v < 1.0:
                kmat[j][k] = -1
            elif v > 1.0:
                kmat[j][k] = 1
            else:
                kmat[j][k] = 0
            if j == k:
                kmat[j][k] = 9

    # Breadth-first expansion over preference reachability.
    # If a path returns to the start node, a preference cycle exists.
    for i in range(1, nattrb + 1):
        nold = 1
        nnew = 0
        jold = [0] * (nattrb + 1)
        jnew = [0] * (nattrb * nattrb + 1)
        jold[1] = i

        for _k1 in range(1, nattrb + 1):
            for k2 in range(1, nold + 1):
                krow = jold[k2]
                nfnd = 0
                jfnd = [0] * (nattrb + 1)
                nfnd, jfnd = CHKROW(krow, nattrb, kmat, nfnd, jfnd)
                if nfnd == 0:
                    continue

                if _in_jfnd(i, nfnd, jfnd):
                    return True

                nnew, jnew = STRNEW(nfnd, nnew, jfnd, jnew)

            nold, jold = STROLD(nnew, nold, jnew, jold)
            nnew = 0
            jnew = [0] * (nattrb * nattrb + 1)
            if nold <= 0:
                break

    return bool(fatal)

def STROLD(nnew, nold, jnew, jold):
    """Converted from: SUBROUTINE STROLD (NNEW,NOLD,JNEW,JOLD)"""
    jtmp = [0] * (nold + 1)
    for k in range(1, nold + 1):
        jtmp[k] = jold[k]

    ntmp = nold
    nold2 = 0
    for k in range(1, nnew + 1):
        j = jnew[k]
        if _in_jfnd(j, ntmp, jtmp):
            continue
        nold2 += 1
        if len(jold) <= nold2:
            jold.append(j)
        else:
            jold[nold2] = j

    return nold2, jold

def STRNEW(nfnd, nnew, jfnd, jnew):
    """Converted from: SUBROUTINE STRNEW (NFND,NNEW,JFND,JNEW)"""
    for j in range(1, nfnd + 1):
        idx = j + nnew
        if len(jnew) <= idx:
            jnew.append(jfnd[j])
        else:
            jnew[idx] = jfnd[j]
    return nnew + nfnd, jnew

def CHKROW(i, nattrb, km, nfnd, jfnd):
    """Converted from: SUBROUTINE CHKROW (I,NATTRB,KM,NFND,JFND)"""
    nf = 0
    for j in range(1, nattrb + 1):
        if (km[i][j] == 0) or (km[i][j] == 1):
            nf += 1
            jfnd[nf] = j
    return nf, jfnd


def INJFND(i, nfnd, jfnd):
    """Fortran-style helper alias."""
    return _in_jfnd(i, nfnd, jfnd)


