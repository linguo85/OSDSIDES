"""
C+
C***********************************************************************
C
C Subroutine UPDTAB
C
C Purpose: Update LP tableau with adapted/new nonlinear constraints.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import List, Tuple


def UPDTAB(
    NACCUM: int,
    NDESV: int,
    NLINCO: int,
    NLINGO: int,
    NNLEQU: int,
    NNLGOA: int,
    NNLINQ: int,
    NNUCON: int,
    IACTVR: List[int],
    IADCON: List[int],
    NEWCON: List[int],
    COFLIN: List[List[float]],
    DG: List[List[float]],
    DGACC: List[List[float]],
    DGNEW: List[List[float]],
    RHS: List[float],
    RHSACC: List[float],
    RHSLIN: List[float],
    RHSNEW: List[float],
    LVCOF: bool,
    NCOL: int,
    NROW: int,
    AMATX: List[List[float]],
    BRHS: List[float],
    CTWO: List[List[float]],
) -> Tuple[int, int, List[List[float]], List[float], List[List[float]]]:
    """Python translation of UPDTAB (Fortran layout retained)."""

    # ------------------------------------------------------------------
    # Generate AMATX
    # - Actual active dimension is (IROW, JCOL)
    # ------------------------------------------------------------------
    JCOL = 0

    # Loop over each design variable.
    # Do not include column in AMATX if variable is fixed.
    for J in range(1, NDESV + 1):
        if IACTVR[J] > 0:
            JCOL += 1
            IROW = 0

            # Loop over (or skip) each linear goal depending on LVCOF.
            # COFLIN rows: first NLINCO constraints, then NLINGO goals.
            if LVCOF:
                if NLINGO > 0:
                    for I in range(1, NLINGO + 1):
                        IROW += 1
                        AMATX[IROW][JCOL] = COFLIN[NLINCO + I][J]
            else:
                IROW += NLINGO

            # Loop over each nonlinear goal.
            if NNLGOA > 0:
                for I in range(1, NNLGOA + 1):
                    IROW += 1
                    AMATX[IROW][JCOL] = DG[NNLINQ + NNLEQU + I][J]

            # Loop over (or skip) each linear constraint depending on LVCOF.
            if LVCOF:
                if NLINCO > 0:
                    for I in range(1, NLINCO + 1):
                        IROW += 1
                        AMATX[IROW][JCOL] = COFLIN[I][J]
            else:
                IROW += NLINCO

            # Loop over each nonlinear inequality constraint.
            if NNLINQ > 0:
                for I in range(1, NNLINQ + 1):
                    if IADCON[I] > 0:
                        IROW += 1
                        AMATX[IROW][JCOL] = DG[I][J]

            # Loop over each nonlinear equality constraint.
            if NNLEQU > 0:
                for I in range(1, NNLEQU + 1):
                    if IADCON[NNLINQ + I] > 0:
                        IROW += 1
                        AMATX[IROW][JCOL] = DG[NNLINQ + I][J]

            # Loop over accumulated nonlinear inequality constraints.
            if NACCUM > 0:
                for I in range(1, NACCUM + 1):
                    IROW += 1
                    AMATX[IROW][JCOL] = DGACC[I][J]

            # Loop over "new" adapted nonlinear inequality constraints.
            if NNUCON > 0:
                for I in range(1, NNUCON + 1):
                    IROW += 1
                    AMATX[IROW][JCOL] = DGNEW[NEWCON[I]][J]

    # ------------------------------------------------------------------
    # Generate BRHS and write constraint deviation coefficients into
    # first row of CTWO.
    # ------------------------------------------------------------------
    IROW = 0

    # Linear goals.
    if LVCOF:
        if NLINGO > 0:
            for I in range(1, NLINGO + 1):
                IROW += 1
                BRHS[IROW] = RHSLIN[NLINCO + I]
    else:
        IROW += NLINGO
    JCOL = JCOL + 2 * NLINGO

    # Nonlinear goals.
    if NNLGOA > 0:
        for I in range(1, NNLGOA + 1):
            IROW += 1
            BRHS[IROW] = RHS[NNLINQ + NNLEQU + I]
    JCOL = JCOL + 2 * NNLGOA

    # Linear constraints.
    if LVCOF:
        if NLINCO > 0:
            for I in range(1, NLINCO + 1):
                IROW += 1
                BRHS[IROW] = RHSLIN[I]
    else:
        IROW += NLINCO
    JCOL = JCOL + 2 * NLINCO

    # Nonlinear inequality constraints.
    if NNLINQ > 0:
        for I in range(1, NNLINQ + 1):
            if IADCON[I] > 0:
                IROW += 1
                BRHS[IROW] = RHS[I]
                JCOL += 2
                CTWO[1][JCOL - 1] = 1.0
                CTWO[1][JCOL] = 0.0

    # Nonlinear equality constraints.
    if NNLEQU > 0:
        for I in range(1, NNLEQU + 1):
            if IADCON[NNLINQ + I] > 0:
                IROW += 1
                BRHS[IROW] = RHS[NNLINQ + I]
                JCOL += 2
                CTWO[1][JCOL - 1] = 1.0
                CTWO[1][JCOL] = 1.0

    # Accumulated nonlinear inequality constraints.
    if NACCUM > 0:
        for I in range(1, NACCUM + 1):
            IROW += 1
            BRHS[IROW] = RHSACC[I]
            JCOL += 2
            CTWO[1][JCOL - 1] = 1.0
            CTWO[1][JCOL] = 0.0

    # "New" adapted nonlinear inequality constraints.
    if NNUCON > 0:
        for I in range(1, NNUCON + 1):
            IROW += 1
            BRHS[IROW] = RHSNEW[NEWCON[I]]
            JCOL += 2
            CTWO[1][JCOL - 1] = 1.0
            CTWO[1][JCOL] = 0.0

    # Active portion sizes.
    NROW = IROW
    NCOL = JCOL

    return NCOL, NROW, AMATX, BRHS, CTWO



