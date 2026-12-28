"""
C+
C***********************************************************************
C
C Subroutine INITSL
C
C Purpose: Initialize synthesis-loop state and working vectors.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, List, Optional

from alplim import MDEVV, MLEVEL, MLINCG, MNLNCG, MDESV
from hjmain import HJMAIN


@dataclass
class _HJTemp:
    LVCOF: bool
    NUOUT: int
    JFLAG: int
    NLINCO: int
    NNLINQ: int
    NNLCON: int
    IADCON: List[int]
    COFLIN: List[List[float]]
    LISIGN: List[int]
    RHSLIN: List[float]
    VILCN: List[float]


def _build_convil(temp: _HJTemp, dfcalc_fn: Callable):
    """Create CONVIL(NDESV, DESVAR) closure used by HJMAIN."""

    def CONVIL(NDESV: int, DESVAR: List[float]) -> float:
        dfncof = [[0.0] * (MDEVV + 1) for _ in range(MLEVEL + 1)]
        devfun = [0.0] * (MLEVEL + 1)
        devvar = [0.0] * (MDEVV + 1)
        gval = [0.0] * (MNLNCG + 1)

        nmpri = 1
        nlingo = 1
        nnlgoa = 1
        lprcov = False
        ipath = 2
        lcovil = (temp.JFLAG == 1)

        condev, _, _, _ = dfcalc_fn(
            temp.NUOUT, ipath, NDESV, nmpri,
            temp.NLINCO, nlingo, temp.NNLINQ, temp.NNLCON, nnlgoa,
            temp.IADCON, temp.LISIGN, lprcov, lcovil, temp.LVCOF,
            temp.COFLIN, temp.RHSLIN, DESVAR, dfncof, temp.VILCN,
            0.0, devfun, devvar, gval,
        )
        return float(condev)

    return CONVIL


def INITSL(
    KUOUT: int,
    LVCFD: bool,
    KLINCO: int,
    KNLINQ: int,
    KNLCON: int,
    NRELV: int,
    NDESV: int,
    IACTVR: List[int],
    KADCON: List[int],
    NHJMAX: int,
    HJEXPA: float,
    HJCONT: float,
    HJSTEP: float,
    HJEPSY: float,
    HJDELT: float,
    DESVAR: List[float],
    VBOUNS: List[List[float]],
    COFLDU: List[List[float]],
    LISIDU: List[int],
    RHSLDU: List[float],
    VILDU: List[float],
    CONMIN: float,
    *,
    dfcalc_fn: Callable,
    write_fn=None,
):
    """Python translation of INITSL with original flow preserved."""

    temp = _HJTemp(
        LVCOF=LVCFD,
        NUOUT=KUOUT,
        JFLAG=0,
        NLINCO=KLINCO,
        NNLINQ=KNLINQ,
        NNLCON=KNLCON,
        IADCON=[0] * (MNLNCG + 1),
        COFLIN=[[0.0] * (MDESV + 1) for _ in range(MLINCG + 1)],
        LISIGN=[0] * (MLINCG + 1),
        RHSLIN=[0.0] * (MLINCG + 1),
        VILCN=[0.0] * (MNLNCG + 1),
    )

    for j in range(1, MNLNCG + 1):
        temp.VILCN[j] = VILDU[j]
        temp.IADCON[j] = KADCON[j]

    for j in range(1, MLINCG + 1):
        temp.LISIGN[j] = LISIDU[j]
        temp.RHSLIN[j] = RHSLDU[j]
        for k in range(1, MDESV + 1):
            temp.COFLIN[j][k] = COFLDU[j][k]

    y = [0.0] * (NDESV + 1)
    ymin = [0.0] * (NDESV + 1)
    ymax = [0.0] * (NDESV + 1)
    ystep = [0.0] * (NDESV + 1)

    for j in range(1, NDESV + 1):
        y[j] = DESVAR[j]
        ymin[j] = VBOUNS[1][j]
        ymax[j] = VBOUNS[2][j]
        if j <= NRELV:
            ystep[j] = HJSTEP * (ymax[j] - ymin[j])
        else:
            ystep[j] = 0.0
        if IACTVR[j] == 0:
            ystep[j] = 0.0

    convil_fn = _build_convil(temp, dfcalc_fn)

    if temp.NLINCO >= 1:
        temp.JFLAG = 1
        maxlin = 10000
        fbest, _ = HJMAIN(
            convil_fn, temp.NUOUT, NDESV, maxlin,
            HJEXPA, HJCONT, HJEPSY, HJDELT,
            y, ymin, ymax, ystep, 0.0, False,
        )
        CONMIN = fbest

    if temp.NNLCON >= 1:
        temp.JFLAG = 2
        maxnln = NHJMAX
        fbest, _ = HJMAIN(
            convil_fn, temp.NUOUT, NDESV, maxnln,
            HJEXPA, HJCONT, HJEPSY, HJDELT,
            y, ymin, ymax, ystep, 0.0, False,
        )
        CONMIN = fbest

    for j in range(1, NDESV + 1):
        DESVAR[j] = y[j]

    return CONMIN, DESVAR


