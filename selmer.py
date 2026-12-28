"""
C+
C***********************************************************************
C
C Subroutine SELMER
C
C Purpose: Selection merit scoring/ranking for candidate decisions.
C
C***********************************************************************
C-
"""
from __future__ import annotations

import json
from pathlib import Path

from selcal import SELCAL
from selprt import SELPRT
from selsen import SELSEN


_SELCACHE = {}


def _load_problem_from_json(path: str):
    p = Path(path)
    if not p.exists():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None

    nalt = int(data.get("nalt", 0))
    nattrb = int(data.get("nattrb", 0))
    if nalt <= 0 or nattrb <= 0:
        return None

    idaltn = [""] + list(data.get("idaltn", [f"ALT{i}" for i in range(1, nalt + 1)]))
    idattb = [""] + list(data.get("idattb", [f"ATT{j}" for j in range(1, nattrb + 1)]))
    ptitle = list(data.get("ptitle", ["Selection Problem", p.stem]))
    if len(ptitle) < 2:
        ptitle = ptitle + [""] * (2 - len(ptitle))
    jatprf = [0] + list(data.get("jatprf", [1] * nattrb))
    rimpnm = [0.0] + list(data.get("rimpnm", [1.0 / nattrb] * nattrb))
    delrat = [0.0] + list(data.get("delrat", [0.0] * nattrb))
    delrmp = float(data.get("delrmp", 0.0))
    lselpp = bool(data.get("lselpp", False))
    lsnsit = bool(data.get("lsnsit", False))

    attbnd = [[0.0] * (nattrb + 1) for _ in range(3)]
    raw_attbnd = data.get("attbnd", [[0.0] * nattrb, [0.0] * nattrb])
    for j in range(1, nattrb + 1):
        attbnd[1][j] = float(raw_attbnd[0][j - 1])
        attbnd[2][j] = float(raw_attbnd[1][j - 1])

    rating = [[0.0] * (nattrb + 1) for _ in range(nalt + 1)]
    raw_rating = data.get("rating", [[0.0] * nattrb for _ in range(nalt)])
    for i in range(1, nalt + 1):
        for j in range(1, nattrb + 1):
            rating[i][j] = float(raw_rating[i - 1][j - 1])

    return {
        "nalt": nalt,
        "nattrb": nattrb,
        "idaltn": idaltn,
        "idattb": idattb,
        "ptitle": ptitle,
        "jatprf": jatprf,
        "rimpnm": rimpnm,
        "attbnd": attbnd,
        "rating": rating,
        "delrat": delrat,
        "delrmp": delrmp,
        "lselpp": lselpp,
        "lsnsit": lsnsit,
    }


def _ensure_default_problem(nselpr, idfile, ratnew, ncpatt, numatt):
    # Keep one in-memory problem snapshot per selection problem number.
    # This mimics the "read once, reuse many times" behavior from the legacy flow.
    if nselpr in _SELCACHE:
        return _SELCACHE[nselpr]

    loaded = _load_problem_from_json(idfile)
    if loaded is not None:
        _SELCACHE[nselpr] = loaded
        return loaded

    rb = 1 if len(ratnew) > 0 and isinstance(ratnew[0], list) and (len(ratnew) == 0 or len(ratnew[0]) == 0) else 0
    nalt = len(ratnew) - rb
    if nalt <= 0:
        nalt = 3
    max_att = max([int(numatt[k]) for k in range(1, ncpatt + 1)] + [ncpatt, 1])
    nattrb = max_att

    idaltn = [""] + [f"ALT{i}" for i in range(1, nalt + 1)]
    idattb = [""] + [f"ATT{j}" for j in range(1, nattrb + 1)]
    ptitle = ["Selection Problem", f"Problem {nselpr}"]
    jatprf = [0] + [1] * nattrb
    rimpnm = [0.0] + [1.0 / nattrb] * nattrb
    attbnd = [[0.0] * (nattrb + 1) for _ in range(3)]
    rating = [[0.0] * (nattrb + 1) for _ in range(nalt + 1)]
    delrat = [0.0] + [0.0] * nattrb

    for i in range(1, nalt + 1):
        for j in range(1, nattrb + 1):
            rating[i][j] = float(i + j)

    _SELCACHE[nselpr] = {
        "nalt": nalt,
        "nattrb": nattrb,
        "idaltn": idaltn,
        "idattb": idattb,
        "ptitle": ptitle,
        "jatprf": jatprf,
        "rimpnm": rimpnm,
        "attbnd": attbnd,
        "rating": rating,
        "delrat": delrat,
        "delrmp": 0.0,
        "lselpp": False,
        "lsnsit": False,
    }
    return _SELCACHE[nselpr]


def SELMER(nselpr, lprsel, lsense, nuout, idfile, ncpatt, numatt, ratnew, ialtrk, amerit):
    """Converted from: SUBROUTINE SELMER (NSELPR, LPRSEL, LSENSE,  NUOUT, IDFILE, NCPATT, NUMATT, RATNEW, IALTRK, AMERIT)"""
    problem = _ensure_default_problem(nselpr, idfile, ratnew, ncpatt, numatt)

    nalt = problem["nalt"]
    nattrb = problem["nattrb"]
    idaltn = problem["idaltn"]
    idattb = problem["idattb"]
    ptitle = problem["ptitle"]
    jatprf = problem["jatprf"]
    rimpnm = problem["rimpnm"]
    attbnd = problem["attbnd"]
    rating = problem["rating"]
    delrat = problem["delrat"]
    delrmp = problem["delrmp"]
    lselpp = problem["lselpp"]

    # Apply coupled attribute updates from caller.
    # NUMATT maps caller-provided coupled columns in RATNEW to global attribute ids.
    if ncpatt > 0:
        nb = 1 if len(numatt) >= ncpatt + 1 else 0
        rb = 1 if len(ratnew) >= nalt + 1 else 0
        cb = 1 if len(ratnew[rb]) >= ncpatt + 1 else 0
        for k in range(1, ncpatt + 1):
            j = int(numatt[k if nb else k - 1])
            if j < 1 or j > nattrb:
                continue
            for i in range(1, nalt + 1):
                rating[i][j] = float(ratnew[i if rb else i - 1][k if cb else k - 1])

    ratnm = [[0.0] * (nattrb + 1) for _ in range(nalt + 1)]
    if len(ialtrk) < nalt + 1:
        ialtrk[:] = [0] * (nalt + 1)
    if len(amerit) < nalt + 1:
        amerit[:] = [0.0] * (nalt + 1)

    SELCAL(nalt, nattrb, jatprf, attbnd, rating, rimpnm, ialtrk, amerit, ratnm)

    if lprsel:
        # Keep print/sensitivity call order aligned with original SELMER orchestration.
        SELPRT(nalt, nattrb, nuout, nuout, ialtrk, jatprf, amerit, attbnd, rating, ratnm, rimpnm, idaltn, idattb, ptitle, lselpp)
        if lsense:
            smerit = [0.0] * (nalt + 1)
            delmfv = [0.0] * (nalt + 1)
            irkmax = [0] * (nalt + 1)
            irkmin = [0] * (nalt + 1)
            SELSEN(nalt, nattrb, nuout, ialtrk, ratnm, delrat, rimpnm, delrmp, smerit, delmfv, irkmax, irkmin, idaltn)

    return ialtrk, amerit


