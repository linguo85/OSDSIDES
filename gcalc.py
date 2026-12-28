"""
C+
C***********************************************************************
C
C Subroutine GCALC
C
C Purpose: User model evaluation wrapper for nonlinear constraints/goals.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import Callable, List, Optional

from alplim import MDESV, MNLNCG


def _to_zero_based_design(ndesv: int, desvar: List[float]) -> List[float]:
    """Convert a 1-based DSIDES design vector into the 0-based USRSET input."""
    if len(desvar) >= ndesv + 1:
        return [float(desvar[i]) for i in range(1, ndesv + 1)]
    return [float(desvar[i]) for i in range(ndesv)]


def GCALC(
    IPATH: int,
    NDESV: int,
    NNLCON: int,
    NNLGOA: int,
    NUOUT: int,
    DESVAR: List[float],
    GVAL: Optional[List[float]] = None,
    usrset_fn: Optional[Callable] = None,
):
    """
    Python translation of Fortran subroutine GCALC.

    Returns a 1-based `GVAL` list by default to match DSIDES array conventions.
    """
    if usrset_fn is None:
        from press import USRSET as usrset_fn

    if GVAL is None:
        GVAL = [0.0] * (MNLNCG + 1)

    constr = [0.0] * max(1, MNLNCG)
    goals = [0.0] * max(1, MNLNCG)

    d0 = _to_zero_based_design(NDESV, DESVAR)

    # Call user supplied routine for nonlinear constraints/goals.
    usrset_fn(IPATH, NDESV, MNLNCG, NUOUT, d0, constr, goals)

    # Write values into Fortran-style output vector GVAL.
    if NNLCON > 0 and IPATH in (1, 2):
        for i in range(1, NNLCON + 1):
            GVAL[i] = float(constr[i - 1])

    if NNLGOA > 0 and IPATH in (1, 3):
        for i in range(1, NNLGOA + 1):
            GVAL[NNLCON + i] = float(goals[i - 1])

    return GVAL


