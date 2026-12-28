"""
C+
C***********************************************************************
C
C Subroutine PRPPCF
C
C Purpose: Write postprocessor coefficient output records.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List, TextIO


def PRPPCF(
    NUPPC: TextIO,
    PTITLE: List[str],
    NDESV: int,
    NDEVAR: int,
    NMPRI: int,
    NNLINQ: int,
    NNLEQU: int,
    NNLGOA: int,
    NTITER: int,
    VBOUNS: List[List[float]],
    IDDESV: List[str],
    IDDEVR: List[str],
    IDNLCO: List[str],
    IDNLGO: List[str],
):
    """Python translation of PRPPCF."""
    NUPPC.write(f"{PTITLE[1]}\n")
    NUPPC.write(f"{PTITLE[2]}\n")

    NUPPC.write(f"{NDESV} {NDEVAR}    = NDESV, NDEVAR\n")
    NUPPC.write(f"{NNLINQ} {NNLEQU} {NNLGOA}    = nnlinq, nnlequ, nnlgoa\n")
    NUPPC.write(f"{NMPRI}    = nmpri\n")
    NUPPC.write(f"{NTITER}    = Total number of iterations performed\n")

    for i in range(1, NDESV + 1):
        NUPPC.write(
            f"{IDDESV[i]} {VBOUNS[1][i]:.12g} {VBOUNS[2][i]:.12g}    : Bounds on variable {i}\n"
        )

    for i in range(1, NDEVAR + 1):
        NUPPC.write(f"{IDDEVR[i]}    = Name of deviation variable {i}\n")

    for i in range(1, NNLINQ + NNLEQU + 1):
        NUPPC.write(f"{IDNLCO[i]}    = Name of nonlinear constraint {i}\n")

    for i in range(1, NNLGOA + 1):
        NUPPC.write(f"{IDNLGO[i]}    = Name of nonlinear goal {i}\n")


