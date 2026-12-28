"""
C+
C***********************************************************************
C
C Program ALPCTL
C
C Purpose: Main ALP control flow: parse options and run ALPMOD cycles.
C
C***********************************************************************
C-
"""
from alpmod import ALPMOD_RUN

def _block_payload(data, key):
    if not hasattr(data, "blocks_raw") or not isinstance(getattr(data, "blocks_raw"), dict):
        return []
    rows = list(data.blocks_raw.get(key, []) or [])
    if rows and str(rows[0]).strip().upper().startswith(key):
        rows = rows[1:]
    return rows

def _parse_stopcr(data):
    # STOPCR line in press.py raw often looks like:
    # "1  0  50  0.0005  0.0005"
    max_cycles = 50
    delrem = 5e-4
    stop_tol = 5e-4
    lst = _block_payload(data, "STOPCR")
    if lst and len(lst) > 0:
        parts = lst[0].strip().split()
        if len(parts) >= 3:
            try:
                max_cycles = int(float(parts[2]))
            except (ValueError, TypeError):
                pass
        if len(parts) >= 4:
            try:
                delrem = float(parts[3])
            except (ValueError, TypeError):
                pass
        if len(parts) >= 5:
            try:
                stop_tol = float(parts[4])
            except (ValueError, TypeError):
                pass
    return max_cycles, delrem, stop_tol


def _parse_usrmod(data):
    # Default: keep adaptive options on.
    ladap = True
    ladrem = True
    lst = _block_payload(data, "USRMOD")
    if lst and len(lst) > 0:
        parts = lst[0].strip().split()
        # Historic datasets often store 0/1 flags; use first two flags
        # as adaptation / reduced-move toggles when present.
        if len(parts) >= 1:
            try:
                ladap = int(float(parts[0])) != 0
            except (ValueError, TypeError):
                pass
        if len(parts) >= 2:
            try:
                ladrem = int(float(parts[1])) != 0
            except (ValueError, TypeError):
                pass
    return ladap, ladrem


def _parse_adremo(data):
    nadrem = 20
    delrem = None
    lst = _block_payload(data, "ADREMO")
    if lst and len(lst) > 0:
        parts = lst[0].strip().split()
        if len(parts) >= 1:
            try:
                nadrem = int(float(parts[0]))
            except (ValueError, TypeError):
                pass
        if len(parts) >= 2:
            try:
                delrem = float(parts[1])
            except (ValueError, TypeError):
                pass
    return nadrem, delrem

def ALPCTL_RUN(
    data,
    *,
    dfcalc,
    adremo,
    lexsml,
    copytx,
    write_fn=None,
    x_start=None
):
    def w(s):
        if write_fn is not None:
            write_fn(s)

    max_cycles, delrem, stop_tol = _parse_stopcr(data)
    ladap, ladrem = _parse_usrmod(data)
    nadrem, delrem_from_adremo = _parse_adremo(data)
    if delrem_from_adremo is not None:
        delrem = delrem_from_adremo

    w("\n")
    w("============================================================\n")
    w("OUTPUT FROM MODULE ALPCTL (Python translation)\n")
    w("============================================================\n")
    w(
        f"[ALPCTL] max_cycles={max_cycles}  NADREM={nadrem}  DELREM={delrem}  "
        f"LADAP={ladap}  LADREM={ladrem}  stop_tol={stop_tol}\n\n"
    )

    bestX, bestCon, bestDev, best_iter, completed_cycles = ALPMOD_RUN(
        data,
        dfcalc=dfcalc,
        adremo=adremo,
        lexsml=lexsml,
        copytx=copytx,
        write_fn=write_fn,
        max_cycles=max_cycles,
        NADREM=nadrem,
        DELREM=delrem,
        LADAP=ladap,
        LADREM=ladrem,
        stop_tol=stop_tol,
        x_start=x_start
    )

    w("\n[ALPCTL] final best:\n")
    w(f"  BEST_CYCLE={best_iter}\n")
    w(f"  CONDEV={bestCon}  DEVFUN[1]={bestDev[1] if len(bestDev)>1 else bestDev[0]}\n")
    w("------------------------------------------------------------\n")
    return bestX, bestCon, bestDev, best_iter, completed_cycles


