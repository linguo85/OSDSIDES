"""
C+
C***********************************************************************
C
C Subroutine INITAB
C
C Purpose: Initialize LP tableau, bounds, and priority-weight structures.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List

from alplim import MGOLMX, MLEVEL, MVARMX


def INITAB(
    NDESV: int,
    NRELV: int,
    NDISV: int,
    NDEVAR: int,
    NLINCO: int,
    NLINGO: int,
    NMPRI: int,
    NNLGOA: int,
    IACTVR: List[int],
    LISIGN: List[int],
    COFLIN: List[List[float]],
    DFNCOF: List[List[float]],
    RHSLIN: List[float],
    VBOUNS: List[List[float]],
    LVCOF: bool,
    NFIX: int,
    NRFIX: int,
    AMATX: List[List[float]],
    BLO: List[float],
    BUP: List[float],
    BRHS: List[float],
    CTWO: List[List[float]],
):
    """Python translation of INITAB (Fortran layout retained)."""

    jcol = 0

    # Determine active real variables.
    for j in range(1, NRELV + 1):
        if IACTVR[j] > 0:
            jcol += 1
            BLO[jcol] = VBOUNS[1][j]
            BUP[jcol] = VBOUNS[2][j]

    NRFIX = NRELV - jcol

    # Determine active integer variables.
    for j in range(NRELV + 1, NRELV + NDISV + 1):
        if IACTVR[j] > 0:
            jcol += 1
            BLO[jcol] = VBOUNS[1][j]
            BUP[jcol] = VBOUNS[2][j]

    # Determine active selection variables.
    for j in range(NRELV + NDISV + 1, NDESV + 1):
        if IACTVR[j] > 0:
            jcol += 1
            BLO[jcol] = VBOUNS[1][j]
            BUP[jcol] = VBOUNS[2][j]

    NFIX = NDESV - jcol

    # Deviation variable bounds.
    for j in range(jcol + 1, MVARMX + 1):
        BLO[j] = 0.0
        BUP[j] = -1.0

    # Initialize deviation portion of AMATX.
    for irow in range(1, MGOLMX + 1):
        for j in range(NDESV + 1, MVARMX + 1):
            AMATX[irow][j] = 0.0

    for irow in range(1, MGOLMX + 1):
        j = NDESV - NFIX + 2 * irow - 1
        if j + 1 <= MVARMX:
            AMATX[irow][j] = 1.0
            AMATX[irow][j + 1] = -1.0

    # Fill linear coefficients when USRLIN is not used.
    if not LVCOF:
        jcol = 0
        for j in range(1, NDESV + 1):
            if IACTVR[j] > 0:
                jcol += 1
                irow = 0

                if NLINGO > 0:
                    for i in range(1, NLINGO + 1):
                        irow += 1
                        AMATX[irow][jcol] = COFLIN[NLINCO + i][j]

                irow += NNLGOA

                if NLINCO > 0:
                    for i in range(1, NLINCO + 1):
                        irow += 1
                        AMATX[irow][jcol] = COFLIN[i][j]

    # Build BRHS.
    for irow in range(1, MGOLMX + 1):
        BRHS[irow] = 0.0

    if not LVCOF:
        irow = 0
        if NLINGO > 0:
            for i in range(1, NLINGO + 1):
                irow += 1
                BRHS[irow] = RHSLIN[NLINCO + i]

        irow += NNLGOA

        if NLINCO > 0:
            for i in range(1, NLINCO + 1):
                irow += 1
                BRHS[irow] = RHSLIN[i]

    # Build CTWO.
    for j in range(1, NDESV - NFIX + 1):
        for i in range(1, NMPRI + 2):
            CTWO[i][j] = 0.0

    jcol = NDESV - NFIX
    for j in range(1, NDEVAR + 1):
        jcol += 1
        CTWO[1][jcol] = 0.0
        for i in range(2, NMPRI + 2):
            CTWO[i][jcol] = DFNCOF[i - 1][j]

    if NLINCO > 0:
        for j in range(1, NLINCO + 1):
            jcol += 2
            if LISIGN[j] == 2:
                CTWO[1][jcol - 1] = 1.0
                CTWO[1][jcol] = 1.0
            elif LISIGN[j] == 3:
                CTWO[1][jcol - 1] = 1.0
                CTWO[1][jcol] = 0.0
            elif LISIGN[j] == 1:
                CTWO[1][jcol - 1] = 0.0
                CTWO[1][jcol] = 1.0

            for i in range(2, NMPRI + 2):
                CTWO[i][jcol - 1] = 0.0
                CTWO[i][jcol] = 0.0

    for j in range(jcol + 1, MVARMX + 1):
        for i in range(1, NMPRI + 2):
            CTWO[i][j] = 0.0

    return NFIX, NRFIX, AMATX, BLO, BUP, BRHS, CTWO


