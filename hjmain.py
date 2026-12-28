"""
C+
C***********************************************************************
C
C Subroutine HJMAIN
C
C Purpose: Hooke-Jeeves pattern search driver for local optimization.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from typing import Callable, List


def HJLIMS(X: float, XMIN: float, XMAX: float) -> float:
    """Bound projection helper used by HJMAIN."""
    if X < XMIN:
        X = XMIN
    if X > XMAX:
        X = XMAX
    return X


def HJMAIN(
    ZFUNC: Callable[[int, List[float]], float],
    NUOUT: int,
    NVS: int,
    MAXF: int,
    EXPA: float,
    RED: float,
    EEPS: float,
    EDEL: float,
    Y: List[float],
    YMIN: List[float],
    YMAX: List[float],
    YSTEP: List[float],
    FBEST: float,
    LTRACE: bool,
    write_fn=None,
):
    """
    Python translation of HJMAIN.

    All vectors are expected as 1-based arrays (`index 0` unused).
    Returns `(FBEST, MAXF)` and updates `Y` in-place.
    """

    _writer = None
    if write_fn is not None:
        argc = getattr(getattr(write_fn, "__code__", None), "co_argcount", None)
        if argc == 1:
            def _writer(msg: str):
                write_fn(msg)
        else:
            def _writer(msg: str):
                write_fn(NUOUT, msg)

    def w(msg: str):
        if LTRACE and _writer is not None:
            _writer(msg)

    NVAR = NVS
    MAXEVL = MAXF
    EXPAND = EXPA
    REDUCE = RED
    EPSY = EEPS
    DELTA = EDEL

    w(
        f" I * Number of variables              = {NVAR:3d}\n"
        f"     Maximum number of function calls = {MAXEVL:6d}\n"
        f"     Expansion factor                 = {EXPAND:12.5g}\n"
        f"     Contraction factor               = {REDUCE:12.5g}\n"
        f"     Desired convergence              = {EPSY:12.5g}\n"
        f"     Minimum step size                = {DELTA:12.5g}\n\n"
    )

    X = [0.0] * (NVAR + 1)
    XBASE = [0.0] * (NVAR + 1)
    XSTR = [0.0] * (NVAR + 1)
    XMIN = [0.0] * (NVAR + 1)
    XMAX = [0.0] * (NVAR + 1)
    STEP = [0.0] * (NVAR + 1)

    for i in range(1, NVAR + 1):
        X[i] = Y[i]
        XBASE[i] = Y[i]
        XMIN[i] = YMIN[i]
        XMAX[i] = YMAX[i]
        STEP[i] = YSTEP[i]

    SIZE = 1.0
    FBASE = float(ZFUNC(NVAR, X))
    NCOUNT = 1

    if FBASE < EPSY:
        w("  I * Absolute Convergence achieved\n")
        for j in range(1, NVAR + 1):
            Y[j] = XBASE[j]
        return FBASE, NCOUNT

    while True:
        IMPROV = False
        FPATT = FBASE
        for i in range(1, NVAR + 1):
            XBASE[i] = X[i]

        # Exploratory move
        for k in range(1, NVAR + 1):
            if STEP[k] == 0.0:
                continue

            found_this_k = False
            for kpert in (-1.0, 1.0):
                xtmp = X[k]
                X[k] = HJLIMS(X[k] + kpert * STEP[k], XMIN[k], XMAX[k])
                FNEW = float(ZFUNC(NVAR, X))
                NCOUNT += 1

                if NCOUNT >= MAXEVL:
                    w("  I * Maximum number of function evaluations reached\n")
                    for j in range(1, NVAR + 1):
                        Y[j] = XBASE[j]
                    return FBASE, NCOUNT

                if FPATT < EPSY:
                    for j in range(1, NVAR + 1):
                        X[j] = XBASE[j]
                    FBASE = FPATT
                    w("  I * Absolute Convergence achieved\n")
                    for j in range(1, NVAR + 1):
                        Y[j] = XBASE[j]
                    return FBASE, NCOUNT

                if FNEW < FPATT:
                    FPATT = FNEW
                    IMPROV = True
                    found_this_k = True
                    break
                X[k] = xtmp

            if found_this_k:
                continue

        # Successful exploratory move
        if IMPROV:
            w("  I * New pattern found\n")
            for j in range(1, NVAR + 1):
                w(f"     {j:3d}  {XBASE[j]:12.5g}  {X[j]:12.5g}\n")
            w(f"\n       F  {FBASE:12.5g}  {FPATT:12.5g}\n" + " " + "-" * 38 + "\n")
            while True:
                for k in range(1, NVAR + 1):
                    XSTR[k] = X[k]

                for k in range(1, NVAR + 1):
                    X[k] = HJLIMS(XBASE[k] + EXPAND * (X[k] - XBASE[k]), XMIN[k], XMAX[k])

                for k in range(1, NVAR + 1):
                    XBASE[k] = XSTR[k]
                FBASE = FPATT

                FPATT = float(ZFUNC(NVAR, X))
                if FPATT < EPSY:
                    for k in range(1, NVAR + 1):
                        X[k] = XBASE[k]
                    FBASE = FPATT
                    w("  I * Absolute Convergence achieved\n")
                    for j in range(1, NVAR + 1):
                        Y[j] = XBASE[j]
                    return FBASE, NCOUNT

                NCOUNT += 1
                if NCOUNT >= MAXEVL:
                    w("  I * Maximum number of function evaluations reached\n")
                    for j in range(1, NVAR + 1):
                        Y[j] = XBASE[j]
                    return FBASE, NCOUNT

                if FPATT < FBASE:
                    w("  I *  Acceleration successful\n")
                    for j in range(1, NVAR + 1):
                        w(f"     {j:3d}  {XBASE[j]:12.5g}  {X[j]:12.5g}\n")
                    w(f"\n       F  {FBASE:12.5g}  {FPATT:12.5g}\n" + " " + "-" * 38 + "\n")
                    continue
                w("  I * Acceleration failed\n")
                break

            continue

        # Unsuccessful exploratory move -> reduce step sizes
        SIZE *= REDUCE
        w(f"  I * Reduced step size = {SIZE:12.5g}\n")
        if SIZE < DELTA:
            w("  I * Minimum step size reached\n")
            break

        for k in range(1, NVAR + 1):
            STEP[k] *= REDUCE

    for j in range(1, NVAR + 1):
        Y[j] = XBASE[j]
    return FBASE, NCOUNT

