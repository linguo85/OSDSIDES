"""
C+
C***********************************************************************
C
C Subroutine SUNTIM
C
C Purpose: Timing utility equivalent to original TIMER routine.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from datetime import datetime
from time import process_time


def _now_triplet():
    # Preserve legacy 3-slot timer vector contract: user, system, total.
    user = process_time()
    system = 0.0
    total = user + system
    return [user, system, total]


def _ensure_3(arr):
    while len(arr) < 3:
        arr.append(0.0)


def _write(nuout, msg):
    if hasattr(nuout, "write"):
        nuout.write(msg)
        return
    print(msg, end="")


def _set_systim(systim, value):
    if isinstance(systim, list) and len(systim) > 0:
        systim[0] = value
    return value


def TIMER(nuout, kode, timcom, systim, reftim, exetim):
    """Converted from: SUBROUTINE TIMER (NUOUT, KODE, TIMCOM, SYSTIM, REFTIM, EXETIM)"""
    _ensure_3(reftim)
    _ensure_3(exetim)

    if kode == 0:
        return _set_systim(systim, datetime.now().strftime("%a %b %d %H:%M:%S %Y"))

    if kode in (1, 2):
        now = _now_triplet()
        exetim[0], exetim[1], exetim[2] = now[0], now[1], now[2]
        return systim, exetim

    if kode == 3:
        # KODE=3 returns elapsed values relative to caller-provided reference.
        now = _now_triplet()
        exetim[0] = now[0] - reftim[0]
        exetim[1] = now[1] - reftim[1]
        exetim[2] = now[2] - reftim[2]
        return systim, exetim

    if kode in (-1, -2):
        now = _now_triplet()
        exetim[0], exetim[1], exetim[2] = now[0], now[1], now[2]
        _write(nuout, f"\n * Sun/OS - Timer results * \n   {timcom}\n")
        _write(nuout, "   Elapsed (CPU)time in seconds:\n")
        _write(nuout, f"         User   = {exetim[0]:10.3g}\n")
        _write(nuout, f"         System = {exetim[1]:10.3g}\n")
        _write(nuout, "       + -------------------------- \n")
        _write(nuout, f"         Total  = {exetim[2]:10.3g}\n\n")
        return systim, exetim

    if kode == -3:
        now = _now_triplet()
        exetim[0] = now[0] - reftim[0]
        exetim[1] = now[1] - reftim[1]
        exetim[2] = now[2] - reftim[2]
        _write(nuout, f"\n * Sun/OS - Timer results * \n   {timcom}\n")
        _write(nuout, "   Elapsed (CPU)time in seconds:\n")
        _write(nuout, f"         User   = {exetim[0]:10.3g}\n")
        _write(nuout, f"         System = {exetim[1]:10.3g}\n")
        _write(nuout, "       + -------------------------- \n")
        _write(nuout, f"         Total  = {exetim[2]:10.3g}\n\n")
        return systim, exetim

    if kode == -10:
        _write(nuout, f"\n * Sun/OS - Timer results * \n   {timcom}\n")
        _write(nuout, "   Elapsed (CPU)time in seconds:\n")
        _write(nuout, f"         User   = {reftim[0]:10.3g}\n")
        _write(nuout, f"         System = {reftim[1]:10.3g}\n")
        _write(nuout, "       + -------------------------- \n")
        _write(nuout, f"         Total  = {reftim[2]:10.3g}\n\n")
        return systim, exetim

    _write(nuout, "\n *W*  INCORRECT TIMER OPTION GIVEN !\n")
    return systim, exetim


