"""
C+
C***********************************************************************
C
C Subroutine PRMULT
C
C Purpose: Print/report MULTIPLEX iteration and basis information.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List

from alputl import MKNAME


def PRMULT(
    NDESV: int,
    NFIX: int,
    NMPRI: int,
    NUOUT: int,
    INUMSY: int,
    NACCUM: int,
    NLINCO: int,
    NLINGO: int,
    NNLEQU: int,
    NNLGOA: int,
    NNLINQ: int,
    NNUCON: int,
    IADCON: List[int],
    NACCON: List[int],
    NEWCON: List[int],
    DJMAT: List[List[float]],
    IDLICO: List[str],
    IDLIGO: List[str],
    IDNLCO: List[str],
    IDNLGO: List[str],
    write_fn=None,
):
    """Python translation of PRMULT (text output helper)."""

    def w(line: str):
        if write_fn is not None:
            write_fn(NUOUT, line + "\n")

    iddfun = [""] * (NMPRI + 2)
    iddfun[1] = "CONLEV"
    for j in range(2, NMPRI + 2):
        iddfun[j] = MKNAME("PLEV", j - 1)

    idcags = []
    idcags.extend([f"  {IDLIGO[i]}  " for i in range(1, NLINGO + 1)])
    idcags.extend([f"  {IDNLGO[i]}  " for i in range(1, NNLGOA + 1)])
    idcags.extend([f"  {IDLICO[i]}  " for i in range(1, NLINCO + 1)])

    for i in range(1, NNLINQ + 1):
        if IADCON[i] > 0:
            idcags.append(f"  {IDNLCO[i]}  ")

    for i in range(1, NNLEQU + 1):
        idx = NNLINQ + i
        if IADCON[idx] > 0:
            idcags.append(f"  {IDNLCO[idx]}  ")

    for i in range(1, NACCUM + 1):
        idcags.append(f"{IDNLCO[NACCON[i]]}:A{i:02d}"[:10].ljust(10))

    for i in range(1, NNUCON + 1):
        idcags.append(f"{IDNLCO[NEWCON[i]]}:N{i:02d}"[:10].ljust(10))

    w(f"DUAL VARIABLES (SHADOW PRICES) FOR SYNTHESIS CYCLE {INUMSY:3d}")
    w("-" * 74)

    total = len(idcags)
    start = 1
    while start <= total:
        stop = min(start + 3, total)
        head = "".join([f"\t {idcags[j - 1]:10s} " for j in range(start, stop + 1)])
        w(head)
        for k in range(1, NMPRI + 2):
            vals = []
            for j in range(start, stop + 1):
                col = NDESV - NFIX + 2 * j - 1
                vals.append(f"\t{DJMAT[k][col]:12.6g}")
            w(f"{iddfun[k]:6s}   " + "".join(vals))
        start += 4

    w("-" * 74)


