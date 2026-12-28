"""
DSIDES user-facing entry point.

This script is intended to be packaged as a standalone Windows executable.
It unifies the translated program entry points:
  - ALP (main optimization flow)
  - ALP-EXPORT (postprocessor export)
  - SELECT (selection helper)
"""
from __future__ import annotations

import argparse
import ast
import contextlib
import copy
import importlib
import io
import math
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Callable

from adremo import ADREMO
from alpdat import ALPData, LinearExpr, VariableDef, read_alpdat
from alpctl import ALPCTL_RUN
from alputl import COPYTX, LEXSML
from dfcalc import DFCALC as DFCALC_CORE
from expctl import EXPCTL
from prppcf import PRPPCF
from selmer import SELMER


_SAFE_MATH_NAMES = {
    name: getattr(math, name)
    for name in dir(math)
    if not name.startswith("_")
}
_SAFE_MATH_NAMES["pi"] = math.pi
_SAFE_MATH_NAMES["abs"] = abs
_SAFE_MATH_NAMES["max"] = max
_SAFE_MATH_NAMES["min"] = min

_SIGN_LABELS = {
    "LE": "<=",
    "EQ": "=",
    "GE": ">=",
}
_SIGN_CODES = {value: key for key, value in _SIGN_LABELS.items()}
_LEGACY_SIGN_CODES = {
    "Less than or equal": "LE",
    "Equal": "EQ",
    "Greater than or equal": "GE",
}


def _sign_label(sign: str, default: str = "LE") -> str:
    code = _sign_code(sign, default)
    return _SIGN_LABELS.get(code, sign if sign in _SIGN_CODES else _SIGN_LABELS[default])


def _sign_code(sign: str, default: str = "LE") -> str:
    text = str(sign or default).strip()
    upper = text.upper()
    if upper in _SIGN_LABELS:
        return upper
    if text in _LEGACY_SIGN_CODES:
        return _LEGACY_SIGN_CODES[text]
    return _SIGN_CODES.get(text, default)


def _safe_eval_formula(expr: str, values: dict[str, float]) -> float:
    """
    Evaluate a small arithmetic formula entered in the GUI.
    Allowed: numbers, named variables, + - * / ** %, parentheses, and math names.
    """
    allowed_names = {**_SAFE_MATH_NAMES, **values}
    tree = ast.parse(expr, mode="eval")

    for node in ast.walk(tree):
        if isinstance(
            node,
            (
                ast.Expression,
                ast.BinOp,
                ast.UnaryOp,
                ast.Constant,
                ast.Name,
                ast.Load,
                ast.Add,
                ast.Sub,
                ast.Mult,
                ast.Div,
                ast.Pow,
                ast.Mod,
                ast.USub,
                ast.UAdd,
            ),
        ):
            continue
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name) or node.func.id not in _SAFE_MATH_NAMES:
                raise ValueError(f"Unsupported function in formula: {expr}")
            continue
        raise ValueError(f"Unsupported formula syntax: {expr}")

    code = compile(tree, "<formula>", "eval")
    return float(eval(code, {"__builtins__": {}}, allowed_names))


def make_formula_usrset(variable_names, analysis_rows, constraint_rows, goal_rows):
    variable_names = [name.strip() for name in variable_names if name.strip()]
    analysis_rows = [(name.strip(), expr.strip()) for name, expr in analysis_rows if name.strip() and expr.strip()]
    normalized_constraints = []
    for row in constraint_rows:
        if len(row) >= 4:
            _name, expr, sign, target = row[:4]
            normalized_constraints.append((expr.strip(), _sign_code(sign, "GE"), str(target).strip() or "0"))
        else:
            _name, expr = row[:2]
            normalized_constraints.append((expr.strip(), "RAW", "0"))
    goal_exprs = [expr.strip() for _name, expr in goal_rows]

    def _usrset(IPATH, NDESV, MNLNCG, NOUT, DESVAR, CONSTR, GOALS):
        values = {}
        for idx, name in enumerate(variable_names):
            if idx < len(DESVAR):
                values[name] = float(DESVAR[idx])
                values[name.upper()] = float(DESVAR[idx])
                values[name.lower()] = float(DESVAR[idx])

        for name, expr in analysis_rows:
            val = _safe_eval_formula(expr, values)
            values[name] = val
            values[name.upper()] = val
            values[name.lower()] = val

        if (IPATH == 1) or (IPATH == 2):
            for idx, (expr, sign, target) in enumerate(normalized_constraints):
                if not expr:
                    continue
                if idx < len(CONSTR):
                    expr_val = _safe_eval_formula(expr, values)
                    if sign == "RAW":
                        CONSTR[idx] = expr_val
                    else:
                        target_val = _safe_eval_formula(target, values)
                        if sign == "LE":
                            CONSTR[idx] = target_val - expr_val
                        else:
                            CONSTR[idx] = expr_val - target_val

        if (IPATH == 1) or (IPATH == 3):
            for idx, expr in enumerate(goal_exprs):
                if not expr:
                    continue
                if idx < len(GOALS):
                    GOALS[idx] = _safe_eval_formula(expr, values)

    return _usrset


def _alpdata_to_dat_text(data) -> str:
    lines = []
    ptitle1 = data.ptitles[0] if len(data.ptitles) > 0 else "Problem Title"
    ptitle2 = data.ptitles[1] if len(data.ptitles) > 1 else "Generated DSIDES Problem"
    lines.extend(["PTITLE  : Problem Title", ptitle1, ptitle2, ""])
    lines.extend([
        "NUMSYS  : Number of system variables",
        f"    {data.nrelv}    {data.ndisv}    {data.nvsel}",
        "",
        "SYSVAR   : System variable information",
    ])
    for v in data.variables:
        lines.append(f"{v.name}  {v.number}      {v.xmin:g}       {v.xmax:g}       {v.xguess:g}")

    lines.extend([
        "",
        "NUMCAG  : Number of constraints and goals",
        f"    {data.nlinco}    {data.nnlinq}     {data.nnlequ}    {data.nlingo}    {data.nnlgoa}",
    ])

    if data.lin_constraints:
        lines.append("LINCON  : Linear constraints")
        for item in data.lin_constraints:
            lines.append(f"{item.name} {item.nterms} :")
            lines.append("  " + " ".join(item.terms_raw or [f"({idx},{coef:g})" for idx, coef in item.terms]))
            sign = item.sign_raw or {1: "LE", 2: "EQ", 3: "GE"}.get(item.sign_code, "LE")
            lines.append(f"{sign} {item.rhs:g}")

    if data.lin_goals:
        lines.append("LINGOL  : Linear goals")
        for idx_goal, item in enumerate(data.lin_goals, start=1):
            lines.append(f"{item.name} {idx_goal} {item.nterms} :")
            lines.append("  " + " ".join(item.terms_raw or [f"({idx},{coef:g})" for idx, coef in item.terms]))
            lines.append(f"{item.rhs:g}")

    for block_name in ("DEVFUN", "STOPCR", "NLINCO", "NLINGO", "XPLORE", "ALPOUT", "USRMOD", "OPTIMP"):
        raw = data.blocks_raw.get(block_name, []) if hasattr(data, "blocks_raw") else []
        if raw:
            lines.extend(["", f"{block_name}  : Generated block"])
            for item in raw:
                if item.strip().upper().startswith(block_name):
                    continue
                lines.append(item)

    lines.extend(["", "ENDPRB  : Stop reading the data file at this point", ""])
    return "\n".join(lines)


def _alpdata_python_source(data) -> str:
    variable_lines = [
        f"        VariableDef({v.number!r}, {v.name!r}, {v.vtype!r}, {float(v.xmin)!r}, {float(v.xmax)!r}, {float(v.xguess)!r}),"
        for v in data.variables
    ]
    lin_constraint_lines = [
        (
            "        LinearExpr("
            f"name={item.name!r}, nterms={int(item.nterms)!r}, terms_raw={list(item.terms_raw)!r}, "
            f"terms={list(item.terms)!r}, sign_raw={item.sign_raw!r}, sign_code={int(item.sign_code)!r}, rhs={float(item.rhs)!r}),"
        )
        for item in data.lin_constraints
    ]
    lin_goal_lines = [
        (
            "        LinearExpr("
            f"name={item.name!r}, nterms={int(item.nterms)!r}, terms_raw={list(item.terms_raw)!r}, "
            f"terms={list(item.terms)!r}, sign_raw={item.sign_raw!r}, sign_code={int(item.sign_code)!r}, rhs={float(item.rhs)!r}),"
        )
        for item in data.lin_goals
    ]
    return (
        "    d = ALPData()\n"
        f"    d.ptitles = {list(data.ptitles)!r}\n"
        f"    d.nrelv = {int(data.nrelv)!r}\n"
        f"    d.ndisv = {int(data.ndisv)!r}\n"
        f"    d.nvsel = {int(data.nvsel)!r}\n"
        f"    d.nvint = {int(data.nvint)!r}\n"
        f"    d.ndesv = {int(data.ndesv)!r}\n"
        f"    d.lvdisc = {bool(data.lvdisc)!r}\n"
        "    d.variables = [\n"
        + "\n".join(variable_lines)
        + "\n    ]\n"
        f"    d.nlinco = {int(data.nlinco)!r}\n"
        f"    d.nnlinq = {int(data.nnlinq)!r}\n"
        f"    d.nnlequ = {int(data.nnlequ)!r}\n"
        f"    d.nlingo = {int(data.nlingo)!r}\n"
        f"    d.nnlgoa = {int(data.nnlgoa)!r}\n"
        f"    d.nnltot = {int(data.nnltot)!r}\n"
        f"    d.nnlcon = {int(data.nnlcon)!r}\n"
        f"    d.ndevar = {int(data.ndevar)!r}\n"
        "    d.lin_constraints = [\n"
        + "\n".join(lin_constraint_lines)
        + "\n    ]\n"
        "    d.lin_goals = [\n"
        + "\n".join(lin_goal_lines)
        + "\n    ]\n"
        f"    d.blocks_raw = {dict(data.blocks_raw)!r}\n"
        "    return d\n"
    )


def _problem_module_source(data, variable_names, analysis_rows, constraint_rows, goal_rows) -> str:
    return (
        '"""Generated DSIDES problem file. Edit through the DSIDES GUI when possible."""\n'
        "from alpdat import ALPData, LinearExpr, VariableDef\n"
        "from dsides_app import make_formula_usrset\n"
        "\n"
        "def get_alpdata():\n"
        f"{_alpdata_python_source(data)}\n"
        f"_VARIABLE_NAMES = {variable_names!r}\n"
        f"_ANALYSIS_ROWS = {analysis_rows!r}\n"
        f"_CONSTRAINT_ROWS = {constraint_rows!r}\n"
        f"_GOAL_ROWS = {goal_rows!r}\n\n"
        "USRSET = make_formula_usrset(_VARIABLE_NAMES, _ANALYSIS_ROWS, _CONSTRAINT_ROWS, _GOAL_ROWS)\n"
    )


def _new_blank_alpdata(title: str, nvars: int, ncons: int, ngoals: int) -> ALPData:
    if nvars <= 0:
        raise ValueError("Number of variables must be at least 1.")
    if ncons < 0 or ngoals < 0:
        raise ValueError("Constraints and goals cannot be negative.")

    data = ALPData()
    clean_title = title.strip() or "New DSIDES Problem"
    data.ptitles = ["Problem Title", f"    {clean_title}"]
    data.nrelv = nvars
    data.ndisv = 0
    data.nvsel = 0
    data.nvint = 0
    data.ndesv = nvars
    data.lvdisc = False
    data.variables = [
        VariableDef(i, f"x{i}", "R", 0.0, 1.0, 0.5)
        for i in range(1, nvars + 1)
    ]

    data.nlinco = 0
    data.nnlinq = ncons
    data.nnlequ = 0
    data.nlingo = 0
    data.nnlgoa = ngoals
    data.nnltot = ncons + ngoals
    data.nnlcon = ncons
    data.ndevar = 2 * ngoals
    data.lin_constraints = []
    data.lin_goals = []
    goal_terms = " ".join(f"({i},{1.0 if i == 1 else 0.0:g})" for i in range(1, max(ngoals, 1) + 1))
    data.blocks_raw = {
        "DEVFUN": [
            "   1    : level",
            f"   1 {max(ngoals, 1)}  : level 1 terms",
            goal_terms or "(1,1)",
        ],
        "STOPCR": ["1  0  50  0.0005  0.0005"],
        "NLINCO": [f"con{i}  {i} : nonlinear constraint {i}" for i in range(1, ncons + 1)],
        "NLINGO": [f"goal{i} {i} : nonlinear goal {i}" for i in range(1, ngoals + 1)],
        "ALPOUT": ["     1   1   1   0   0   0   0   0  1  1"],
        "USRMOD": ["    1   0   0   0"],
        "OPTIMP": ["    -0.05   0.5  0.005"],
    }
    return data


def _linear_terms_from_formula(expr: str, var_names: list[str]) -> list[tuple[int, float]]:
    values0 = {name: 0.0 for name in var_names}
    values0.update({name.upper(): 0.0 for name in var_names})
    values0.update({name.lower(): 0.0 for name in var_names})
    base = _safe_eval_formula(expr, values0)
    if abs(base) > 1e-9:
        raise ValueError("Linear constraint left side cannot include a constant term. Put constants in RHS.")

    terms = []
    for idx, name in enumerate(var_names, start=1):
        values = dict(values0)
        values[name] = 1.0
        values[name.upper()] = 1.0
        values[name.lower()] = 1.0
        coef = _safe_eval_formula(expr, values) - base
        if abs(coef) > 1e-12:
            terms.append((idx, coef))
    return terms


def _build_dfncof_from_blocks(data):
    """
    Parse FORTRAN-style DEVFUN/ACHFUN raw block into a 1-based DFNCOF matrix.
    Mirrors ALPDAT block-7 logic:
      IF NUM < 0 -> IVAR = 2*ABS(NUM)-1
      ELSE       -> IVAR = 2*NUM
      DFNCOF(NLEVEL, IVAR) = VAL
    """
    ndevar = 2 * (data.nlingo + data.nnlgoa)
    raw = _raw_block_payload(data, "DEVFUN") or _raw_block_payload(data, "ACHFUN")

    def _ints(s: str):
        return [int(x) for x in re.findall(r"[+-]?\d+", s)]

    def _pairs(s: str):
        pat = r"\(\s*([+-]?\d+)\s*,\s*([+-]?\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?)\s*\)"
        return [(int(a), float(b)) for a, b in re.findall(pat, s)]

    nmpri = 1
    if raw:
        head = _ints(raw[0])
        if head:
            nmpri = max(1, head[0])

    dfncof = [[0.0] * (ndevar + 1) for _ in range(nmpri + 1)]

    # Default fallback: if no parseable DEVFUN terms, keep level-1 all ones.
    parsed_any = False
    i = 1
    while i < len(raw):
        hdr = _ints(raw[i])
        if len(hdr) < 2:
            i += 1
            continue
        nlevel = hdr[0]
        nterms = hdr[1]
        i += 1

        terms = []
        while i < len(raw) and len(terms) < nterms:
            terms.extend(_pairs(raw[i]))
            i += 1
        if not (1 <= nlevel <= nmpri):
            continue

        for num, val in terms[:nterms]:
            ksgn = 0 if num < 0 else 1
            num_abs = abs(num)
            ivar = 2 * num_abs - 1 + ksgn
            if 1 <= ivar <= ndevar:
                dfncof[nlevel][ivar] = val
                parsed_any = True

    if (not parsed_any) and nmpri >= 1:
        for j in range(1, ndevar + 1):
            dfncof[1][j] = 1.0

    return nmpri, dfncof


def _build_linear_data(data):
    ndesv = data.ndesv
    nlinco = data.nlinco
    nlingo = data.nlingo

    lisign = [0] * (nlinco + nlingo + 1)
    iadcon = [0] * (nlinco + nlingo + 1)
    coflin = [[0.0] * (ndesv + 1) for _ in range(nlinco + nlingo + 1)]
    rhslin = [0.0] * (nlinco + nlingo + 1)

    for i, c in enumerate(data.lin_constraints, start=1):
        lisign[i] = c.sign_code
        rhslin[i] = c.rhs
        for (k, a) in c.terms:
            coflin[i][k] = a

    for offset, g in enumerate(data.lin_goals, start=1):
        i = nlinco + offset
        lisign[i] = g.sign_code
        rhslin[i] = g.rhs
        for (k, a) in g.terms:
            coflin[i][k] = a

    return lisign, iadcon, coflin, rhslin


def _make_dfcalc_press(data, usrset_fn) -> Callable:
    ndesv = data.ndesv
    nlinco = data.nlinco
    nlingo = data.nlingo
    nmpri = max(1, int(getattr(data, "nmpri", 1) or 1))
    nnlinq = data.nnlinq
    nnlcon = data.nnlcon
    nnlgoa = data.nnlgoa

    lisign, iadcon, coflin, rhslin = _build_linear_data(data)
    # DFCALC indexes IADCON over nonlinear constraints (1..NNLCON).
    # Some problems (e.g., test.py) have no linear rows, so make sure
    # IADCON is still long enough and defaults to active constraints.
    if len(iadcon) <= nnlcon:
        iadcon.extend([1] * (nnlcon + 1 - len(iadcon)))
    for j in range(1, nnlcon + 1):
        if iadcon[j] == 0:
            iadcon[j] = 1
    lvcof = [0.0, 0.0]
    dfncof = getattr(data, "dfncof_matrix", None)
    if not dfncof:
        ndevar = 2 * (nlingo + nnlgoa)
        dfncof = [[0.0] * (ndevar + 1) for _ in range(nmpri + 1)]
        for j in range(1, ndevar + 1):
            dfncof[1][j] = 1.0
    vilcn = [0.0] * (nnlcon + nnlgoa + 1)

    def _gcalc_press(ipath, ndesv_, nnlcon_, nnlgoa_, nuout, desvar):
        des0 = [0.0] * ndesv_
        for j in range(1, ndesv_ + 1):
            des0[j - 1] = desvar[j]

        constr = [0.0] * max(1, nnlcon_)
        goals = [0.0] * max(1, nnlgoa_)
        usrset_fn(ipath, ndesv_, max(nnlcon_, nnlgoa_, 1), nuout, des0, constr, goals)

        gout = [0.0] * (nnlcon_ + nnlgoa_ + 1)
        for j in range(1, nnlcon_ + 1):
            gout[j] = constr[j - 1]
        for j in range(1, nnlgoa_ + 1):
            gout[nnlcon_ + j] = goals[j - 1]
        return gout

    def dfcalc_press(
        nuout,
        ipath,
        ndesv_,
        nmpri_,
        nlinco_,
        nlingo_,
        nnlinq_,
        nnlcon_,
        nnlgoa_,
        iadcon_,
        lisign_,
        lprcov,
        lcovil,
        lvcof_,
        coflin_,
        rhslin_,
        xvect,
        dfncof_,
        vilcn_,
    ):
        return DFCALC_CORE(
            nuout,
            ipath,
            ndesv_,
            nmpri_,
            nlinco_,
            nlingo_,
            nnlinq_,
            nnlcon_,
            nnlgoa_,
            iadcon_,
            lisign_,
            lprcov,
            lcovil,
            lvcof_,
            coflin_,
            rhslin_,
            xvect,
            dfncof_,
            vilcn_,
            GCALC=_gcalc_press,
        )

    def dfcalc_simple(x):
        return dfcalc_press(
            6,
            3,
            ndesv,
            nmpri,
            nlinco,
            nlingo,
            nnlinq,
            nnlcon,
            nnlgoa,
            iadcon,
            lisign,
            False,
            False,
            lvcof,
            coflin,
            rhslin,
            x,
            dfncof,
            vilcn,
        )

    def adremo_simple(convx1, desvx1, desvx2, dfunx1, nadrem, delrem):
        return ADREMO(
            6,
            ndesv,
            data.nrelv,
            nmpri,
            nnlinq,
            nlinco,
            nlingo,
            nnlcon,
            nnlgoa,
            iadcon,
            lisign,
            False,
            coflin,
            rhslin,
            dfncof,
            vilcn,
            nadrem,
            delrem,
            convx1,
            desvx1,
            desvx2,
            dfunx1,
            dfcalc_press,
            LEXSML,
            COPYTX,
        )

    return dfcalc_simple, adremo_simple


def _load_problem_module(problem: str):
    if not re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", problem):
        raise ValueError(f"Unsupported problem name '{problem}'.")
    mod = importlib.import_module(problem)
    get_data = getattr(mod, "get_alpdata", None)
    usrset = getattr(mod, "USRSET", None)
    if get_data is None or usrset is None:
        raise ValueError(f"Problem module '{problem}.py' must define get_alpdata() and USRSET().")
    return get_data, usrset


def _available_problem_modules():
    names = ["press", "test", "codp"]
    for path in sorted(Path.cwd().glob("generated_*.py")):
        name = path.stem
        if name not in names:
            names.append(name)
    return names


def _raw_block_payload(data, key):
    blocks = getattr(data, "blocks_raw", {}) if hasattr(data, "blocks_raw") else {}
    raw = blocks.get(key, []) if isinstance(blocks, dict) else []
    raw = list(raw or [])
    if raw and str(raw[0]).strip().upper().startswith(key):
        raw = raw[1:]
    return raw


def _collect_names(data):
    ndesv = data.ndesv
    nlinco = data.nlinco
    nnlcon = data.nnlcon
    nnlequ = data.nnlequ
    nnlgoa = data.nnlgoa
    ndevar = 2 * (data.nlingo + data.nnlgoa)

    iddesv = [""] + [str(v.name).strip() for v in data.variables]

    iddevr = [""] + [f"DEVR{i}" for i in range(1, ndevar + 1)]

    # Nonlinear-constraint names must cover NNLCON entries.
    idnlco = [""] + [f"NLCO{i}" for i in range(1, nnlcon + 1)]
    idnlgo = [""] + [f"NLGO{i}" for i in range(1, nnlgoa + 1)]

    raw_nlco = _raw_block_payload(data, "NLINCO")
    raw_nlgo = _raw_block_payload(data, "NLINGO")

    for i in range(1, min(len(idnlco), len(raw_nlco) + 1)):
        tok = raw_nlco[i - 1].strip().split()
        if tok:
            idnlco[i] = tok[0]
    for i in range(1, min(len(idnlgo), len(raw_nlgo) + 1)):
        tok = raw_nlgo[i - 1].strip().split()
        if tok:
            idnlgo[i] = tok[0]

    return iddesv, iddevr, idnlco, idnlgo


def _write_ppi_compatible(
    ppi_path: Path,
    data,
    ntiter: int,
    desvar,
    devvar,
    condev,
    devfun,
    gval,
):
    """
    Write ALPPPI.DAT in a shape that current expctl.py parser accepts.
    """
    ndesv = data.ndesv
    ndevar = 2 * (data.nlingo + data.nnlgoa)
    nmpri = max(1, int(getattr(data, "nmpri", 1) or 1))
    nnlt = data.nnlinq + data.nnlequ + data.nnlgoa
    zeros_rhs = [0.0] * (nnlt + 1)
    zeros_2d = [[0.0] * (ndesv + 1) for _ in range(nnlt + 1)]

    ppi_path.parent.mkdir(parents=True, exist_ok=True)
    with ppi_path.open("w", encoding="utf-8") as f:
        p1 = data.ptitles[0] if len(data.ptitles) >= 1 else "Problem Title"
        p2 = data.ptitles[1] if len(data.ptitles) >= 2 else "DSIDES Python Run"
        f.write(f"{p1}\n")
        f.write(f"{p2}\n")

        # Iteration blocks.
        for it in range(1, ntiter + 1):
            f.write("ITERATION_BLOCK\n")
            f.write(f"{it}\n")
            f.write("DESVAR_DEVVAR\n")
            for i in range(1, ndesv + 1):
                f.write(f"{desvar[i]}\n")
            for i in range(1, ndevar + 1):
                f.write(f"{devvar[i] if i < len(devvar) else 0.0}\n")
            f.write("CONDEV_DEVFUN\n")
            f.write(f"{condev}\n")
            for i in range(1, nmpri + 1):
                f.write(f"{devfun[i] if i < len(devfun) else 0.0}\n")
            for nc in range(1, nnlt + 1):
                f.write(f"{gval[nc] if nc < len(gval) else 0.0}\n")
                f.write(f"{zeros_rhs[nc]}\n")
                for j in range(1, ndesv + 1):
                    f.write(f"{zeros_2d[nc][j]}\n")
                for j in range(1, ndesv + 1):
                    f.write(f"{zeros_2d[nc][j]}\n")
                for j in range(1, ndesv + 1):
                    f.write(f"{zeros_2d[nc][j]}\n")

        # Final solution block expected by expctl.py
        f.write("FINAL_BLOCK\n")
        f.write(f"{ntiter + 1}\n")
        f.write("FINAL_DESVAR_DEVVAR\n")
        for i in range(1, ndesv + 1):
            f.write(f"{desvar[i]}\n")
        for i in range(1, ndevar + 1):
            f.write(f"{devvar[i] if i < len(devvar) else 0.0}\n")
        f.write("FINAL_CONDEV_DEVFUN\n")
        f.write(f"{condev}\n")
        for i in range(1, nmpri + 1):
            f.write(f"{devfun[i] if i < len(devfun) else 0.0}\n")
        for nc in range(1, nnlt + 1):
            f.write(f"{gval[nc] if nc < len(gval) else 0.0}\n")


def _write_postprocessor_files(data, desvar, dfcalc_simple, output_path: str | None, ntiter: int = 1):
    condev, devfun, devvar, gval = dfcalc_simple(desvar)

    # Write into the same directory as ALP output, or current working directory.
    out_dir = Path(output_path).resolve().parent if output_path else Path.cwd()
    ppc_path = out_dir / "ALPPPC.DAT"
    ppi_path = out_dir / "ALPPPI.DAT"

    ndesv = data.ndesv
    ndevar = 2 * (data.nlingo + data.nnlgoa)
    nmpri = max(1, int(getattr(data, "nmpri", 1) or 1))
    vbouns = [[0.0] * (ndesv + 1) for _ in range(3)]
    for j in range(1, ndesv + 1):
        v = data.variables[j - 1]
        vbouns[1][j] = float(v.xmin)
        vbouns[2][j] = float(v.xmax)

    iddesv, iddevr, idnlco, idnlgo = _collect_names(data)

    with ppc_path.open("w", encoding="utf-8") as fppc:
        ptitle = ["", data.ptitles[0] if len(data.ptitles) >= 1 else "Problem Title", data.ptitles[1] if len(data.ptitles) >= 2 else "DSIDES Python Run"]
        PRPPCF(
            fppc,
            ptitle,
            ndesv,
            ndevar,
            nmpri,
            data.nnlinq,
            data.nnlequ,
            data.nnlgoa,
            max(1, int(ntiter)),
            vbouns,
            iddesv,
            iddevr,
            idnlco,
            idnlgo,
        )

    _write_ppi_compatible(
        ppi_path=ppi_path,
        data=data,
        ntiter=max(1, int(ntiter)),
        desvar=desvar,
        devvar=devvar,
        condev=condev,
        devfun=devfun,
        gval=gval,
    )
    return ppc_path, ppi_path


def run_alp(
    output_path: str | None,
    quiet: bool,
    problem: str,
    usrset_override: Callable | None = None,
    data_override=None,
) -> int:
    if data_override is None:
        get_data, usrset = _load_problem_module(problem)
        data = get_data()
    else:
        if usrset_override is None:
            raise ValueError("A loaded DAT problem needs formulas from the USRSET Formula Setup panel.")
        data = data_override
        usrset = usrset_override
    if usrset_override is not None:
        usrset = usrset_override
    nmpri, dfncof = _build_dfncof_from_blocks(data)
    data.nmpri = nmpri
    data.dfncof_matrix = dfncof
    dfcalc_simple, adremo_simple = _make_dfcalc_press(data, usrset)

    out_handle = None
    if output_path:
        p = Path(output_path)
        p.parent.mkdir(parents=True, exist_ok=True)
        out_handle = p.open("w", encoding="utf-8")

    def writer(msg: str):
        if (not quiet) and msg:
            print(msg, end="")
        if out_handle is not None:
            out_handle.write(msg)

    try:
        x_start = [0.0] * (data.ndesv + 1)
        for v in data.variables:
            x_start[v.number] = v.xguess

        best_x, best_con, best_dev, best_iter, completed_cycles = ALPCTL_RUN(
            data,
            dfcalc=dfcalc_simple,
            adremo=adremo_simple,
            lexsml=LEXSML,
            copytx=COPYTX,
            write_fn=writer,
            x_start=x_start,
        )
    finally:
        if out_handle is not None:
            out_handle.close()

    dv = best_dev[1] if isinstance(best_dev, (list, tuple)) and len(best_dev) > 1 else best_dev
    ppc_path, ppi_path = _write_postprocessor_files(data, best_x, dfcalc_simple, output_path, completed_cycles)
    best_iter_label = f"{best_iter} (initial point)" if best_iter == 0 else str(best_iter)
    print("")
    print("DSIDES ALP completed.")
    print(f"Best X: {best_x[1:]}")
    print(f"Best result found at cycle: {best_iter_label}")
    print(f"Total cycles completed: {completed_cycles}")
    print(f"Constraint deviation: {best_con}")
    print(f"Priority-1 deviation: {dv}")
    print(f"Problem: {problem}")
    print(f"PPC file: {ppc_path}")
    print(f"PPI file: {ppi_path}")
    if output_path:
        print(f"Run log: {Path(output_path).resolve()}")
    return 0


def run_export(ppc_path: str, ppi_path: str, output_path: str) -> int:
    result = EXPCTL(ppc_path=ppc_path, ppi_path=ppi_path, output_path=output_path)
    print("DSIDES export completed.")
    print(f"Output: {Path(result['output_path']).resolve()}")
    print(f"NTITER: {result['NTITER']}")
    return 0


def run_select(idfile: str, print_output: bool, run_sensitivity: bool) -> int:
    ialtrk = [0] * 16
    amerit = [0.0] * 16
    SELMER(
        nselpr=1,
        lprsel=print_output,
        lsense=run_sensitivity,
        nuout=None,
        idfile=idfile,
        ncpatt=0,
        numatt=[0],
        ratnew=[],
        ialtrk=ialtrk,
        amerit=amerit,
    )
    pairs = [(i, amerit[i]) for i in range(1, len(ialtrk)) if ialtrk[i] > 0]
    pairs.sort(key=lambda t: t[0])
    print("DSIDES select completed.")
    if pairs:
        print("Rank -> Merit:")
        for rank, merit in pairs:
            print(f"{rank} -> {merit:.6g}")
    else:
        print("No ranking produced. Check select input JSON.")
    return 0


def _hide_console_window():
    if os.name != "nt":
        return
    try:
        import ctypes

        hwnd = ctypes.windll.kernel32.GetConsoleWindow()
        if hwnd:
            ctypes.windll.user32.ShowWindow(hwnd, 0)
    except Exception:
        pass


def run_gui() -> int:
    try:
        import tkinter as tk
        from tkinter import filedialog, messagebox, ttk
    except Exception as exc:
        print(f"[ERROR] GUI is not available: {exc}")
        return 1

    root = tk.Tk()
    root.title("DSIDES Launcher")
    root.geometry("980x820")
    root.after(300, _hide_console_window)

    style = ttk.Style(root)
    style.configure("Formula.TNotebook.Tab", padding=(28, 12), font=("Segoe UI", 14))
    style.map(
        "Formula.TNotebook.Tab",
        padding=[("selected", (30, 13)), ("!selected", (28, 12))],
    )
    style.configure("ChoiceTitle.TLabel", font=("Segoe UI", 10, "bold"))

    dat_path_var = tk.StringVar(value="press.dat")
    py_path_var = tk.StringVar(value="")
    project_title_var = tk.StringVar(value="New DSIDES Problem")
    new_vars_var = tk.StringVar(value="3")
    new_cons_var = tk.StringVar(value="2")
    new_goals_var = tk.StringVar(value="2")
    output_var = tk.StringVar(value="ALPOUT.DAT")
    quiet_var = tk.BooleanVar(value=False)
    advanced_options_open_var = tk.BooleanVar(value=False)
    problem_summary_var = tk.StringVar(value="Loaded: new unsaved project | Run source: UI formulas")
    formula_source_var = tk.StringVar(value="Mode: GUI formulas. Fill these rows, preview, then run.")
    formula_hint_var = tk.StringVar(value="")
    run_source_var = tk.StringVar(value="Run source: UI formulas")
    loaded_problem = {
        "path": None,
        "data": None,
        "name": None,
        "usrset": None,
        "source_kind": "new",
        "has_formula_metadata": True,
        "custom_usrset": False,
    }
    latest_run = {
        "files": [],
        "source_dir": None,
    }

    canvas = tk.Canvas(root, highlightthickness=0)
    main_scroll = ttk.Scrollbar(root, orient="vertical", command=canvas.yview)
    canvas.configure(yscrollcommand=main_scroll.set)
    main_scroll.pack(side="right", fill="y")
    canvas.pack(side="left", fill="both", expand=True)

    frm = ttk.Frame(canvas, padding=12)
    canvas_window = canvas.create_window((0, 0), window=frm, anchor="nw")

    def _sync_scroll_region(_event=None):
        canvas.configure(scrollregion=canvas.bbox("all"))

    def _sync_canvas_width(event):
        canvas.itemconfigure(canvas_window, width=event.width)

    def _on_mousewheel(event):
        canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")

    frm.bind("<Configure>", _sync_scroll_region)
    canvas.bind("<Configure>", _sync_canvas_width)
    canvas.bind_all("<MouseWheel>", _on_mousewheel)

    opts = ttk.LabelFrame(frm, text="Project Setup", padding=10)
    opts.grid(row=0, column=0, columnspan=2, sticky="nsew", pady=(10, 0))
    opts.columnconfigure(0, weight=1)

    ttk.Label(
        opts,
        text="Choose one workflow: load an existing Python problem file, or create a new problem by entering variables and formulas manually.",
        foreground="#333333",
        wraplength=980,
        justify="left",
    ).grid(row=0, column=0, sticky="ew")

    load_choice = ttk.LabelFrame(opts, text="Option 1 - Load existing Python problem", padding=8)
    load_choice.grid(row=1, column=0, sticky="ew", pady=(8, 0))
    load_choice.columnconfigure(1, weight=1)
    ttk.Label(load_choice, text="Use this if you already have a .py model file.", foreground="#555555").grid(
        row=0, column=0, columnspan=4, sticky="w"
    )
    ttk.Label(load_choice, text="Python file (.py)").grid(row=1, column=0, sticky="w", pady=(6, 0))
    ttk.Entry(load_choice, textvariable=py_path_var).grid(row=1, column=1, sticky="ew", padx=(8, 0), pady=(6, 0))
    ttk.Button(load_choice, text="Browse", command=lambda: _browse_py_file()).grid(row=1, column=2, padx=(8, 0), pady=(6, 0))
    ttk.Button(load_choice, text="Load File", command=lambda: _load_py_path(py_path_var.get())).grid(row=1, column=3, padx=(8, 0), pady=(6, 0))
    ttk.Label(
        load_choice,
        text="Loading a file replaces the current manual entry with the contents of that Python problem.",
        foreground="#555555",
        wraplength=860,
        justify="left",
    ).grid(row=2, column=1, columnspan=3, sticky="ew", padx=(8, 0), pady=(2, 0))

    manual_choice = ttk.LabelFrame(opts, text="Option 2 - Create or edit manually", padding=8)
    manual_choice.grid(row=2, column=0, sticky="ew", pady=(8, 0))
    manual_choice.columnconfigure(0, weight=1)
    ttk.Label(
        manual_choice,
        text="Use this if you want to type the variables and formulas yourself. No Python file is needed.",
        foreground="#555555",
        wraplength=980,
        justify="left",
    ).grid(row=0, column=0, sticky="ew")

    new_row = ttk.Frame(manual_choice)
    new_row.grid(row=1, column=0, sticky="ew", pady=(8, 0))
    new_row.columnconfigure(1, weight=2)
    ttk.Label(new_row, text="New project name").grid(row=0, column=0, sticky="w")
    ttk.Entry(new_row, textvariable=project_title_var).grid(row=0, column=1, sticky="ew", padx=(8, 0))
    ttk.Label(new_row, text="New variables").grid(row=0, column=2, sticky="w", padx=(8, 0))
    ttk.Spinbox(new_row, textvariable=new_vars_var, from_=1, to=999, width=6).grid(row=0, column=3, sticky="w", padx=(4, 0))
    ttk.Label(new_row, text="New constraints").grid(row=0, column=4, sticky="w", padx=(8, 0))
    ttk.Spinbox(new_row, textvariable=new_cons_var, from_=0, to=999, width=6).grid(row=0, column=5, sticky="w", padx=(4, 0))
    ttk.Label(new_row, text="New goals").grid(row=0, column=6, sticky="w", padx=(8, 0))
    ttk.Spinbox(new_row, textvariable=new_goals_var, from_=0, to=999, width=6).grid(row=0, column=7, sticky="w", padx=(4, 0))
    ttk.Button(new_row, text="Start Manual Project", command=lambda: _new_project_from_inputs()).grid(row=0, column=8, padx=(8, 0))

    output_row = ttk.Frame(opts)
    output_row.grid(row=3, column=0, sticky="ew", pady=(8, 0))
    output_row.columnconfigure(1, weight=1)
    ttk.Label(output_row, text="Output log file name").grid(row=0, column=0, sticky="w")
    ttk.Entry(output_row, textvariable=output_var).grid(row=0, column=1, sticky="ew", padx=(8, 0))

    advanced_head = ttk.Frame(opts)
    advanced_head.grid(row=4, column=0, sticky="ew", pady=(6, 0))
    advanced_head.columnconfigure(1, weight=1)
    advanced_options_button = ttk.Button(advanced_head, text="Show advanced options")
    advanced_options_button.grid(row=0, column=0, sticky="w")
    ttk.Label(
        advanced_head,
        text="Legacy DAT import and quiet run controls.",
        foreground="#555555",
    ).grid(row=0, column=1, sticky="w", padx=(8, 0))

    advanced_body = ttk.Frame(opts)
    advanced_body.grid(row=5, column=0, sticky="ew", pady=(6, 0))
    advanced_body.columnconfigure(0, weight=1)

    quiet_row = ttk.Frame(advanced_body)
    quiet_row.grid(row=0, column=0, sticky="ew")
    ttk.Checkbutton(quiet_row, text="Quiet run", variable=quiet_var).grid(row=0, column=0, sticky="w")

    dat_row = ttk.Frame(advanced_body)
    dat_row.grid(row=1, column=0, sticky="ew", pady=(6, 0))
    dat_row.columnconfigure(1, weight=1)
    ttk.Label(dat_row, text="Legacy DAT import").grid(row=0, column=0, sticky="w")
    ttk.Entry(dat_row, textvariable=dat_path_var).grid(row=0, column=1, sticky="ew", padx=(8, 0))
    ttk.Button(dat_row, text="Browse", command=lambda: _browse_dat_file()).grid(row=0, column=2, padx=(8, 0))
    ttk.Button(dat_row, text="Load", command=lambda: _load_dat_path(dat_path_var.get())).grid(row=0, column=3, padx=(8, 0))
    dat_help = ttk.Label(
        advanced_body,
        text="Compatibility tool for old DAT inputs. DAT import loads variables and counts only; formulas or a Python USRSET are still needed. Do not load ALPOUT or ALPEXP result files.",
        foreground="#555555",
        wraplength=860,
        justify="left",
    )
    dat_help.grid(row=2, column=0, sticky="ew", padx=(0, 0), pady=(2, 0))

    def _toggle_advanced_options():
        if advanced_options_open_var.get():
            advanced_options_open_var.set(False)
            advanced_body.grid_remove()
            advanced_options_button.configure(text="Show advanced options")
        else:
            advanced_options_open_var.set(True)
            advanced_body.grid()
            advanced_options_button.configure(text="Hide advanced options")

    advanced_options_button.configure(command=_toggle_advanced_options)
    advanced_body.grid_remove()

    ttk.Label(opts, textvariable=problem_summary_var, foreground="#333333", wraplength=980, justify="left").grid(row=6, column=0, sticky="ew", pady=(8, 0))

    formula_frame = ttk.LabelFrame(frm, text="Problem Details and Formulas", padding=10)
    formula_frame.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(10, 0))
    formula_frame.columnconfigure(0, weight=1)

    formula_note = ttk.Label(
        formula_frame,
        text="Review loaded variables and formulas here. Empty formula rows mean the loaded module uses custom Python code.",
        foreground="#555555",
        wraplength=980,
        justify="left",
    )
    formula_note.grid(row=0, column=0, sticky="ew")

    ttk.Label(formula_frame, textvariable=formula_source_var, foreground="#333333", wraplength=980, justify="left").grid(row=1, column=0, sticky="ew", pady=(4, 0))

    formula_help = ttk.Frame(formula_frame)
    formula_help.grid(row=2, column=0, sticky="ew", pady=(6, 0))
    formula_help.columnconfigure(6, weight=1)

    ttk.Label(formula_help, text="Operators:", foreground="#555555").grid(row=0, column=0, sticky="w")
    operator_help = [
        ("+", "add"),
        ("-", "subtract"),
        ("*", "multiply"),
        ("/", "divide"),
        ("**", "power"),
        ("%", "remainder"),
    ]
    for col, (symbol, label) in enumerate(operator_help, start=1):
        ttk.Label(formula_help, text=f"{symbol} {label}", foreground="#555555").grid(row=0, column=col, sticky="w", padx=(12, 0))

    ttk.Label(
        formula_help,
        text="Examples: 2*x1 + 3*x2, (x1 + x2) / 2, x1**2 + sqrt(x2)",
        foreground="#555555",
        wraplength=860,
        justify="left",
    ).grid(row=1, column=1, columnspan=6, sticky="ew", pady=(2, 0), padx=(12, 0))
    ttk.Label(
        formula_help,
        text="Tip: write 2*x instead of 2x; use ** for powers, for example x1**2.",
        foreground="#555555",
        wraplength=860,
        justify="left",
    ).grid(row=2, column=1, columnspan=6, sticky="ew", pady=(2, 0), padx=(12, 0))

    formula_tabs = ttk.Notebook(formula_frame, style="Formula.TNotebook")
    formula_tabs.grid(row=3, column=0, sticky="ew", pady=(8, 0))

    variable_tab = ttk.Frame(formula_tabs, padding=10)
    formula_tab = ttk.Frame(formula_tabs, padding=10)
    linear_tab = ttk.Frame(formula_tabs, padding=10)
    nonlinear_tab = ttk.Frame(formula_tabs, padding=10)
    formula_tabs.add(variable_tab, text="Variables")
    formula_tabs.add(formula_tab, text="Formulas")
    formula_tabs.add(linear_tab, text="Linear")
    formula_tabs.add(nonlinear_tab, text="Nonlinear")
    variable_tab.columnconfigure(0, weight=1)
    formula_tab.columnconfigure(0, weight=1)
    linear_tab.columnconfigure(0, weight=1)
    nonlinear_tab.columnconfigure(0, weight=1)

    variable_head = ttk.Frame(variable_tab)
    variable_head.grid(row=0, column=0, sticky="ew")
    variable_head.columnconfigure(0, weight=1)
    ttk.Label(variable_head, text="Local design variables").grid(row=0, column=0, sticky="w")
    ttk.Button(variable_head, text="Add variable", command=lambda: _add_variable_row()).grid(row=0, column=1, sticky="e")
    variable_grid = ttk.Frame(variable_tab)
    variable_grid.grid(row=1, column=0, sticky="ew", pady=(6, 0))
    variable_grid.columnconfigure(0, weight=3, uniform="varcols")
    variable_grid.columnconfigure(1, weight=2, uniform="varcols")
    variable_grid.columnconfigure(2, weight=2, uniform="varcols")
    variable_grid.columnconfigure(3, weight=2, uniform="varcols")
    variable_grid.columnconfigure(4, weight=0)
    ttk.Label(variable_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(variable_grid, text="Min").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(variable_grid, text="Max").grid(row=0, column=2, sticky="w", padx=(8, 0))
    ttk.Label(variable_grid, text="Initial").grid(row=0, column=3, sticky="w", padx=(8, 0))
    ttk.Label(variable_grid, text="Action").grid(row=0, column=4, sticky="w", padx=(8, 0))

    ttk.Label(linear_tab, textvariable=formula_hint_var, foreground="#555555").grid(row=0, column=0, sticky="w")

    linear_constraint_head = ttk.Frame(linear_tab)
    linear_constraint_head.grid(row=1, column=0, sticky="ew", pady=(6, 0))
    linear_constraint_head.columnconfigure(0, weight=1)
    ttk.Label(linear_constraint_head, text="Linear constraints").grid(row=0, column=0, sticky="w")
    ttk.Button(linear_constraint_head, text="Add linear constraint", command=lambda: _add_linear_row(linear_grid, formula_vars["linear"], "", "", "LE", "")).grid(row=0, column=1, sticky="e")
    linear_grid = ttk.Frame(linear_tab)
    linear_grid.grid(row=2, column=0, sticky="ew", pady=(6, 10))
    linear_grid.columnconfigure(0, weight=0)
    linear_grid.columnconfigure(1, weight=6)
    linear_grid.columnconfigure(2, weight=0)
    linear_grid.columnconfigure(3, weight=1)
    linear_grid.columnconfigure(4, weight=0)
    ttk.Label(linear_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(linear_grid, text="Formula").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(linear_grid, text="Sign").grid(row=0, column=2, sticky="w", padx=(8, 0))
    ttk.Label(linear_grid, text="Target").grid(row=0, column=3, sticky="w", padx=(8, 0))
    ttk.Label(linear_grid, text="Action").grid(row=0, column=4, sticky="w", padx=(8, 0))
    linear_empty_label = ttk.Label(linear_grid, text="No linear constraints. Use Add linear constraint to create one.", foreground="#555555")

    linear_goal_head = ttk.Frame(linear_tab)
    linear_goal_head.grid(row=3, column=0, sticky="ew")
    linear_goal_head.columnconfigure(1, weight=1)
    ttk.Label(linear_goal_head, text="Linear goals").grid(row=0, column=0, sticky="w")
    ttk.Label(linear_goal_head, text="All goal weights").grid(row=0, column=2, sticky="e", padx=(8, 0))
    goal_weights_var = tk.StringVar(value="")
    ttk.Entry(linear_goal_head, textvariable=goal_weights_var, width=24).grid(row=0, column=3, sticky="e", padx=(8, 0))
    ttk.Button(linear_goal_head, text="Add linear goal", command=lambda: _add_linear_goal_row("", "", "")).grid(row=0, column=4, sticky="e", padx=(8, 0))
    linear_goal_grid = ttk.Frame(linear_tab)
    linear_goal_grid.grid(row=4, column=0, sticky="ew", pady=(6, 0))
    linear_goal_grid.columnconfigure(0, weight=0)
    linear_goal_grid.columnconfigure(1, weight=6)
    linear_goal_grid.columnconfigure(2, weight=1)
    linear_goal_grid.columnconfigure(3, weight=0)
    ttk.Label(linear_goal_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(linear_goal_grid, text="Formula").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(linear_goal_grid, text="Target").grid(row=0, column=2, sticky="w", padx=(8, 0))
    ttk.Label(linear_goal_grid, text="Action").grid(row=0, column=3, sticky="w", padx=(8, 0))
    linear_goal_empty_label = ttk.Label(linear_goal_grid, text="No linear goals. Use Add linear goal to create one.", foreground="#555555")

    analysis_head = ttk.Frame(formula_tab)
    analysis_head.grid(row=0, column=0, sticky="ew")
    analysis_head.columnconfigure(0, weight=1)
    ttk.Label(analysis_head, text="Analysis values").grid(row=0, column=0, sticky="w")
    ttk.Button(analysis_head, text="Add analysis value", command=lambda: _add_formula_row(analysis_grid, formula_vars["analysis"], "", "")).grid(row=0, column=1, sticky="e")
    ttk.Label(formula_tab, textvariable=formula_hint_var, foreground="#555555").grid(row=1, column=0, sticky="w", pady=(4, 0))
    analysis_grid = ttk.Frame(formula_tab)
    analysis_grid.grid(row=2, column=0, sticky="ew", pady=(6, 10))
    analysis_grid.columnconfigure(0, weight=0)
    analysis_grid.columnconfigure(1, weight=6)
    analysis_grid.columnconfigure(2, weight=0)
    ttk.Label(analysis_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(analysis_grid, text="Formula or number").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(analysis_grid, text="Action").grid(row=0, column=2, sticky="w", padx=(8, 0))

    ttk.Label(nonlinear_tab, textvariable=formula_hint_var, foreground="#555555").grid(row=0, column=0, sticky="w")

    constraint_head = ttk.Frame(nonlinear_tab)
    constraint_head.grid(row=1, column=0, sticky="ew", pady=(6, 0))
    constraint_head.columnconfigure(0, weight=1)
    ttk.Label(constraint_head, text="Nonlinear constraints").grid(row=0, column=0, sticky="w")
    ttk.Button(constraint_head, text="Add nonlinear constraint", command=lambda: _add_constraint_row(f"CONSTR[{len(formula_vars['constraints'])}]", "", "GE", "0")).grid(row=0, column=1, sticky="e")
    constraint_grid = ttk.Frame(nonlinear_tab)
    constraint_grid.grid(row=2, column=0, sticky="ew", pady=(6, 10))
    constraint_grid.columnconfigure(0, weight=0)
    constraint_grid.columnconfigure(1, weight=6)
    constraint_grid.columnconfigure(2, weight=0)
    constraint_grid.columnconfigure(3, weight=1)
    constraint_grid.columnconfigure(4, weight=0)
    ttk.Label(constraint_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(constraint_grid, text="Formula").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(constraint_grid, text="Sign").grid(row=0, column=2, sticky="w", padx=(8, 0))
    ttk.Label(constraint_grid, text="Target").grid(row=0, column=3, sticky="w", padx=(8, 0))
    ttk.Label(constraint_grid, text="Action").grid(row=0, column=4, sticky="w", padx=(8, 0))

    goal_head = ttk.Frame(nonlinear_tab)
    goal_head.grid(row=3, column=0, sticky="ew")
    goal_head.columnconfigure(1, weight=1)
    ttk.Label(goal_head, text="Nonlinear goals").grid(row=0, column=0, sticky="w")
    ttk.Label(goal_head, text="All goal weights").grid(row=0, column=2, sticky="e", padx=(8, 0))
    ttk.Entry(goal_head, textvariable=goal_weights_var, width=24).grid(row=0, column=3, sticky="e", padx=(8, 0))
    ttk.Button(goal_head, text="Add nonlinear goal", command=lambda: _add_formula_row(goal_grid, formula_vars["goals"], f"GOALS[{len(formula_vars['goals'])}]", "")).grid(row=0, column=4, sticky="e", padx=(8, 0))
    goal_grid = ttk.Frame(nonlinear_tab)
    goal_grid.grid(row=4, column=0, sticky="ew", pady=(6, 0))
    goal_grid.columnconfigure(0, weight=0)
    goal_grid.columnconfigure(1, weight=6)
    goal_grid.columnconfigure(2, weight=0)
    ttk.Label(goal_grid, text="Name").grid(row=0, column=0, sticky="w")
    ttk.Label(goal_grid, text="Formula or number").grid(row=0, column=1, sticky="w", padx=(8, 0))
    ttk.Label(goal_grid, text="Action").grid(row=0, column=2, sticky="w", padx=(8, 0))

    formula_vars = {
        "variables": [],
        "linear": [],
        "linear_goals": [],
        "analysis": [],
        "constraints": [],
        "goals": [],
    }

    def _clear_grid(grid):
        for child in grid.grid_slaves():
            if int(child.grid_info().get("row", 0)) > 0:
                if child in (linear_empty_label, linear_goal_empty_label):
                    child.grid_remove()
                    continue
                child.destroy()

    def _refresh_linear_empty_states():
        if formula_vars["linear"]:
            linear_empty_label.grid_remove()
        else:
            linear_empty_label.grid(row=1, column=0, columnspan=5, sticky="w", pady=(4, 0))

        if formula_vars["linear_goals"]:
            linear_goal_empty_label.grid_remove()
        else:
            linear_goal_empty_label.grid(row=1, column=0, columnspan=4, sticky="w", pady=(4, 0))

    def _clear_variable_rows():
        for child in variable_grid.grid_slaves():
            if int(child.grid_info().get("row", 0)) > 0:
                child.destroy()

    def _confirm_delete(label, detail=""):
        message = f"Delete {label}?"
        if detail:
            message = f"{message}\n\n{detail}"
        return messagebox.askyesno("Confirm delete", message)

    def _all_formula_texts():
        texts = []
        texts.extend(expr.get().strip() for _name, expr in formula_vars["analysis"])
        texts.extend(lhs.get().strip() for _name, lhs, _sign, _rhs in formula_vars["linear"])
        texts.extend(expr.get().strip() for _name, expr, _target in formula_vars["linear_goals"])
        texts.extend(expr.get().strip() for _name, expr, _sign, target in formula_vars["constraints"])
        texts.extend(target.get().strip() for _name, _expr, _sign, target in formula_vars["constraints"])
        texts.extend(expr.get().strip() for _name, expr in formula_vars["goals"])
        return [text for text in texts if text]

    def _formula_references_variable(variable_name):
        name = variable_name.strip()
        if not name:
            return False
        pattern = re.compile(rf"\b{re.escape(name)}\b", re.IGNORECASE)
        return any(pattern.search(text) for text in _all_formula_texts())

    def _delete_widgets(widgets):
        for widget in widgets:
            widget.destroy()

    def _remove_formula_row(grid, store, row_vars, widgets):
        label = row_vars[0].get().strip() or "this row"
        if not _confirm_delete(label):
            return
        if row_vars in store:
            store.remove(row_vars)
        _delete_widgets(widgets)

    def _remove_linear_row(store, row_vars, widgets, default_label):
        label = row_vars[0].get().strip() or default_label
        if not _confirm_delete(label):
            return
        if row_vars in store:
            store.remove(row_vars)
        _delete_widgets(widgets)
        _refresh_linear_empty_states()

    def _remove_variable_row(row_vars, widgets):
        if len(formula_vars["variables"]) <= 1:
            messagebox.showwarning("Cannot delete", "At least one variable is required.")
            return
        label = row_vars[0].get().strip() or "this variable"
        detail = ""
        if _formula_references_variable(label):
            detail = "This variable name appears in one or more formulas. Those formulas may need editing after deletion."
        if not _confirm_delete(label, detail):
            return
        if row_vars in formula_vars["variables"]:
            formula_vars["variables"].remove(row_vars)
        _delete_widgets(widgets)

    def _add_formula_row(grid, store, name="", expr=""):
        row = len(store) + 1
        name_var = tk.StringVar(value=name)
        expr_var = tk.StringVar(value=expr)
        row_vars = (name_var, expr_var)
        name_entry = ttk.Entry(grid, textvariable=name_var, width=18)
        expr_entry = ttk.Entry(grid, textvariable=expr_var)
        delete_button = ttk.Button(grid, text="Delete")
        widgets = (name_entry, expr_entry, delete_button)
        delete_button.configure(command=lambda: _remove_formula_row(grid, store, row_vars, widgets))
        name_entry.grid(row=row, column=0, sticky="ew", pady=1)
        expr_entry.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=1)
        delete_button.grid(row=row, column=2, sticky="ew", padx=(8, 0), pady=1)
        store.append(row_vars)

    def _add_constraint_row(name="", expr="", sign="GE", target="0"):
        row = len(formula_vars["constraints"]) + 1
        name_var = tk.StringVar(value=name)
        expr_var = tk.StringVar(value=expr)
        sign_var = tk.StringVar(value=_sign_label(sign, "GE"))
        target_var = tk.StringVar(value=str(target) if str(target).strip() else "0")
        row_vars = (name_var, expr_var, sign_var, target_var)
        name_entry = ttk.Entry(constraint_grid, textvariable=name_var, width=18)
        expr_entry = ttk.Entry(constraint_grid, textvariable=expr_var)
        sign_box = ttk.Combobox(constraint_grid, textvariable=sign_var, values=list(_SIGN_LABELS.values()), state="readonly", width=4)
        target_entry = ttk.Entry(constraint_grid, textvariable=target_var, width=10)
        delete_button = ttk.Button(constraint_grid, text="Delete")
        widgets = (name_entry, expr_entry, sign_box, target_entry, delete_button)
        delete_button.configure(command=lambda: _remove_formula_row(constraint_grid, formula_vars["constraints"], row_vars, widgets))
        name_entry.grid(row=row, column=0, sticky="ew", pady=1)
        expr_entry.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=1)
        sign_box.grid(row=row, column=2, sticky="ew", padx=(8, 0), pady=1)
        target_entry.grid(row=row, column=3, sticky="ew", padx=(8, 0), pady=1)
        delete_button.grid(row=row, column=4, sticky="ew", padx=(8, 0), pady=1)
        formula_vars["constraints"].append(row_vars)

    def _add_linear_row(grid, store, name="", lhs="", sign="LE", rhs=""):
        row = len(store) + 1
        name_var = tk.StringVar(value=name)
        lhs_var = tk.StringVar(value=lhs)
        sign_var = tk.StringVar(value=_sign_label(sign))
        rhs_var = tk.StringVar(value=rhs)
        row_vars = (name_var, lhs_var, sign_var, rhs_var)
        name_entry = ttk.Entry(grid, textvariable=name_var, width=18)
        lhs_entry = ttk.Entry(grid, textvariable=lhs_var)
        sign_box = ttk.Combobox(grid, textvariable=sign_var, values=list(_SIGN_LABELS.values()), state="readonly", width=4)
        rhs_entry = ttk.Entry(grid, textvariable=rhs_var, width=10)
        delete_button = ttk.Button(grid, text="Delete")
        widgets = (name_entry, lhs_entry, sign_box, rhs_entry, delete_button)
        delete_button.configure(command=lambda: _remove_linear_row(store, row_vars, widgets, "this linear row"))
        name_entry.grid(row=row, column=0, sticky="ew", pady=1)
        lhs_entry.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=1)
        sign_box.grid(row=row, column=2, sticky="ew", padx=(8, 0), pady=1)
        rhs_entry.grid(row=row, column=3, sticky="ew", padx=(8, 0), pady=1)
        delete_button.grid(row=row, column=4, sticky="ew", padx=(8, 0), pady=1)
        store.append(row_vars)
        _refresh_linear_empty_states()

    def _add_linear_goal_row(name="", expr="", target=""):
        row = len(formula_vars["linear_goals"]) + 1
        name_var = tk.StringVar(value=name)
        expr_var = tk.StringVar(value=expr)
        target_var = tk.StringVar(value=target)
        row_vars = (name_var, expr_var, target_var)
        name_entry = ttk.Entry(linear_goal_grid, textvariable=name_var, width=18)
        expr_entry = ttk.Entry(linear_goal_grid, textvariable=expr_var)
        target_entry = ttk.Entry(linear_goal_grid, textvariable=target_var, width=10)
        delete_button = ttk.Button(linear_goal_grid, text="Delete")
        widgets = (name_entry, expr_entry, target_entry, delete_button)
        delete_button.configure(command=lambda: _remove_linear_row(formula_vars["linear_goals"], row_vars, widgets, "this linear goal"))
        name_entry.grid(row=row, column=0, sticky="ew", pady=1)
        expr_entry.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=1)
        target_entry.grid(row=row, column=2, sticky="ew", padx=(8, 0), pady=1)
        delete_button.grid(row=row, column=3, sticky="ew", padx=(8, 0), pady=1)
        formula_vars["linear_goals"].append(row_vars)
        _refresh_linear_empty_states()

    def _add_variable_row(name="", xmin="", xmax="", xguess=""):
        next_idx = len(formula_vars["variables"]) + 1
        name = name or f"x{next_idx}"
        xmin = xmin if xmin != "" else "0"
        xmax = xmax if xmax != "" else "1"
        xguess = xguess if xguess != "" else "0.5"
        row = len(formula_vars["variables"]) + 1
        name_var = tk.StringVar(value=name)
        xmin_var = tk.StringVar(value=xmin)
        xmax_var = tk.StringVar(value=xmax)
        xguess_var = tk.StringVar(value=xguess)
        row_vars = (name_var, xmin_var, xmax_var, xguess_var)
        name_entry = ttk.Entry(variable_grid, textvariable=name_var, width=24)
        xmin_entry = ttk.Entry(variable_grid, textvariable=xmin_var, width=12)
        xmax_entry = ttk.Entry(variable_grid, textvariable=xmax_var, width=12)
        xguess_entry = ttk.Entry(variable_grid, textvariable=xguess_var, width=12)
        delete_button = ttk.Button(variable_grid, text="Delete")
        widgets = (name_entry, xmin_entry, xmax_entry, xguess_entry, delete_button)
        delete_button.configure(command=lambda: _remove_variable_row(row_vars, widgets))
        name_entry.grid(row=row, column=0, sticky="ew", pady=1)
        xmin_entry.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=1)
        xmax_entry.grid(row=row, column=2, sticky="ew", padx=(8, 0), pady=1)
        xguess_entry.grid(row=row, column=3, sticky="ew", padx=(8, 0), pady=1)
        delete_button.grid(row=row, column=4, sticky="ew", padx=(8, 0), pady=1)
        formula_vars["variables"].append(row_vars)

    def _validate_loaded_data(data, source_label):
        if data.ndesv <= 0 or not data.variables:
            raise ValueError(
                f"{source_label} does not look like a DSIDES input DAT/problem. "
                "Missing NUMSYS/SYSVAR variable definitions. "
                "Use an input/generated DAT file, not ALPOUT or ALPEXP output."
            )

    def _populate_formula_panel(data_override=None):
        _clear_variable_rows()
        _clear_grid(linear_grid)
        _clear_grid(linear_goal_grid)
        _clear_grid(analysis_grid)
        _clear_grid(constraint_grid)
        _clear_grid(goal_grid)
        formula_vars["variables"] = []
        formula_vars["linear"] = []
        formula_vars["linear_goals"] = []
        formula_vars["analysis"] = []
        formula_vars["constraints"] = []
        formula_vars["goals"] = []

        data = data_override if data_override is not None else loaded_problem["data"]

        if data is not None:
            if len(data.ptitles) > 1 and str(data.ptitles[1]).strip():
                project_title_var.set(str(data.ptitles[1]).strip())
            new_vars_var.set(str(data.ndesv))
            new_cons_var.set(str(data.nnlcon))
            new_goals_var.set(str(data.nnlgoa))
            names = [str(v.name).strip() for v in data.variables]
            bounds = [(v.xmin, v.xmax, v.xguess) for v in data.variables]
            linear = []
            linear_goals = []
            var_lookup = {v.number: str(v.name).strip() for v in data.variables}
            for item in data.lin_constraints:
                lhs_parts = []
                for idx, coef in item.terms:
                    lhs_parts.append(f"{coef:g}*{var_lookup.get(idx, f'X{idx}')}")
                linear.append((item.name, " + ".join(lhs_parts), item.sign_raw or {1: "LE", 2: "EQ", 3: "GE"}.get(item.sign_code, "LE"), f"{item.rhs:g}"))
            for item in data.lin_goals:
                lhs_parts = []
                for idx, coef in item.terms:
                    lhs_parts.append(f"{coef:g}*{var_lookup.get(idx, f'X{idx}')}")
                linear_goals.append((item.name, " + ".join(lhs_parts), f"{item.rhs:g}"))
            analysis = []
            constraints = [
                (f"CONSTR[{i}]", "", "GE" if i < data.nnlinq else "EQ", "0")
                for i in range(data.nnlcon)
            ]
            goals = [(f"GOALS[{i}]", "") for i in range(data.nnlgoa)]
        else:
            names = []
            bounds = []
            linear = []
            linear_goals = []
            analysis = []
            constraints = []
            goals = []

        for idx, name in enumerate(names):
            xmin, xmax, xguess = bounds[idx] if idx < len(bounds) else ("", "", "")
            _add_variable_row(name, f"{xmin:g}" if isinstance(xmin, (int, float)) else xmin, f"{xmax:g}" if isinstance(xmax, (int, float)) else xmax, f"{xguess:g}" if isinstance(xguess, (int, float)) else xguess)
        for name, lhs, sign, rhs in linear:
            _add_linear_row(linear_grid, formula_vars["linear"], name, lhs, sign, rhs)
        if not linear:
            _add_linear_row(linear_grid, formula_vars["linear"], "", "", "LE", "")
            _add_linear_row(linear_grid, formula_vars["linear"], "", "", "LE", "")
        for name, expr, target in linear_goals:
            _add_linear_goal_row(name, expr, target)
        if not linear_goals:
            _add_linear_goal_row("", "", "")
            _add_linear_goal_row("", "", "")
        for name, expr in analysis:
            _add_formula_row(analysis_grid, formula_vars["analysis"], name, expr)
        if not analysis:
            _add_formula_row(analysis_grid, formula_vars["analysis"], "", "")
            _add_formula_row(analysis_grid, formula_vars["analysis"], "", "")
        for row in constraints:
            if len(row) >= 4:
                name, expr, sign, target = row[:4]
            else:
                name, expr = row[:2]
                sign, target = "GE", "0"
            _add_constraint_row(name, expr, sign, target)
        for name, expr in goals:
            _add_formula_row(goal_grid, formula_vars["goals"], name, expr)
        _refresh_linear_empty_states()

    out_frame = ttk.LabelFrame(frm, text="Run Output", padding=8)
    out_frame.grid(row=3, column=0, columnspan=2, sticky="nsew", pady=(10, 0))
    frm.rowconfigure(3, weight=1)
    frm.columnconfigure(1, weight=1)
    out_frame.rowconfigure(0, weight=1)
    out_frame.columnconfigure(0, weight=1)

    out_text = tk.Text(out_frame, wrap="word", height=12)
    out_text.grid(row=0, column=0, sticky="nsew")
    scroll = ttk.Scrollbar(out_frame, orient="vertical", command=out_text.yview)
    scroll.grid(row=0, column=1, sticky="ns")
    out_text.configure(yscrollcommand=scroll.set)

    def _show_output(text, code=0):
        out_text.delete("1.0", "end")
        out_text.insert("1.0", text)
        out_text.insert("end", f"\nExit code: {code}\n")

    def _formula_rows_from_ui(rows):
        return [(name.get().strip(), expr.get().strip()) for name, expr in rows]

    def _constraint_rows_from_ui():
        return [
            (name.get().strip(), expr.get().strip(), _sign_code(sign.get().strip(), "GE"), target.get().strip() or "0")
            for name, expr, sign, target in formula_vars["constraints"]
        ]

    def _ordered_constraint_rows_from_ui():
        rows = _constraint_rows_from_ui()
        return [row for row in rows if row[2] != "EQ"] + [row for row in rows if row[2] == "EQ"]

    def _linear_rows_from_ui(rows=None):
        rows = formula_vars["linear"] if rows is None else rows
        return [
            (name.get().strip(), lhs.get().strip(), _sign_code(sign.get().strip()), rhs.get().strip())
            for name, lhs, sign, rhs in rows
        ]

    def _linear_goal_rows_from_ui():
        return [
            (name.get().strip(), expr.get().strip(), target.get().strip())
            for name, expr, target in formula_vars["linear_goals"]
        ]

    def _parse_count(text, label, minimum):
        raw = str(text).strip()
        if not re.fullmatch(r"\d+", raw):
            raise ValueError(f"{label} must be a whole number.")
        value = int(raw)
        if value < minimum:
            raise ValueError(f"{label} must be at least {minimum}.")
        return value

    def _validated_variable_rows():
        if not formula_vars["variables"]:
            raise ValueError("At least one variable is required.")

        seen = set()
        rows = []
        for idx, row in enumerate(formula_vars["variables"], start=1):
            name_var, xmin_var, xmax_var, xguess_var = row
            name = name_var.get().strip() or f"x{idx}"
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name):
                raise ValueError(f"Variable {idx} has an invalid name. Use letters, numbers, and underscores; do not start with a number.")
            key = name.lower()
            if key in seen:
                raise ValueError(f"Variable name '{name}' is duplicated.")
            seen.add(key)

            try:
                xmin = float(xmin_var.get().strip())
                xmax = float(xmax_var.get().strip())
                xguess = float(xguess_var.get().strip())
            except ValueError as exc:
                raise ValueError(f"Variable '{name}' needs numeric Min, Max, and Initial values.") from exc

            if xmin > xmax:
                raise ValueError(f"Variable '{name}' needs Min less than or equal to Max.")
            if not xmin <= xguess <= xmax:
                raise ValueError(f"Variable '{name}' Initial must be between Min and Max.")
            rows.append((name, xmin, xmax, xguess))
        return rows

    def _run_source_text():
        if loaded_problem.get("custom_usrset"):
            return "Run source: Python custom USRSET()"
        return "Run source: UI formula rows"

    def _refresh_problem_status():
        data = loaded_problem.get("data")
        if data is None:
            problem_summary_var.set("Loaded: none | Create or load a project to begin")
            formula_source_var.set("Mode: none. Create a new project or load a DAT/Python file.")
            formula_hint_var.set("")
            run_source_var.set("Run source: not ready")
            return

        name = loaded_problem.get("name") or "unsaved project"
        kind = loaded_problem.get("source_kind") or "project"
        nvars = int(getattr(data, "ndesv", 0) or 0)
        ncons = int(getattr(data, "nnlcon", 0) or 0)
        ngoals = int(getattr(data, "nnlgoa", 0) or 0)
        run_text = _run_source_text()
        problem_summary_var.set(
            f"Loaded: {name} ({kind}) | {nvars} variables | {ncons} constraints | {ngoals} goals | {run_text}"
        )
        run_source_var.set(run_text)

        if loaded_problem.get("custom_usrset"):
            if loaded_problem.get("has_formula_metadata"):
                formula_source_var.set(
                    "Mode: Python custom USRSET. Formula rows are shown for review; Run uses the Python USRSET() function."
                )
                formula_hint_var.set("These formulas are a readable preview of the Python model.")
            else:
                formula_source_var.set(
                    "Mode: Python custom USRSET. This file can run, but it does not provide displayable formula rows."
                )
                formula_hint_var.set(
                    "No displayable formulas found. Add _ANALYSIS_ROWS, _CONSTRAINT_ROWS, and _GOAL_ROWS to show them here."
                )
        elif kind == "dat":
            formula_source_var.set("Mode: DAT input. Fill the formula rows below before Preview or Run.")
            formula_hint_var.set("DAT files provide variables and counts; formulas are entered here.")
        else:
            formula_source_var.set("Mode: GUI formulas. These formula rows are editable and will be used when running.")
            formula_hint_var.set("These formula rows will be used by Preview and Run.")

    def _write_loaded_details(buf, data, source_kind):
        iddesv, _iddevr, idnlco, idnlgo = _collect_names(data)

        buf.write("\nLoaded details:\n")
        buf.write("  Project title:\n")
        for title in data.ptitles:
            if str(title).strip():
                buf.write(f"    {str(title).strip()}\n")

        buf.write("  Variables:\n")
        for v in data.variables:
            buf.write(
                f"    {v.number}. {str(v.name).strip()}  "
                f"type={v.vtype}  min={v.xmin:g}  max={v.xmax:g}  initial={v.xguess:g}\n"
            )

        if data.lin_constraints:
            buf.write("  Linear constraints:\n")
            for item in data.lin_constraints:
                terms = " ".join(item.terms_raw or [f"({idx},{coef:g})" for idx, coef in item.terms])
                sign = item.sign_raw or {1: "LE", 2: "EQ", 3: "GE"}.get(item.sign_code, "LE")
                buf.write(f"    {item.name}: {terms} {sign} {item.rhs:g}\n")

        if data.lin_goals:
            buf.write("  Linear goals:\n")
            for item in data.lin_goals:
                terms = " ".join(item.terms_raw or [f"({idx},{coef:g})" for idx, coef in item.terms])
                buf.write(f"    {item.name}: {terms} target {item.rhs:g}\n")

        buf.write("  Non-linear constraints:\n")
        if data.nnlcon:
            ui_constraints = _ordered_constraint_rows_from_ui()
            for idx in range(1, data.nnlcon + 1):
                name = idnlco[idx] if idx < len(idnlco) else f"CONSTR[{idx - 1}]"
                if idx - 1 < len(ui_constraints):
                    _row_name, expr, sign, target = ui_constraints[idx - 1]
                    suffix = f": {expr} {_sign_label(sign)} {target}" if expr else ""
                else:
                    suffix = ""
                buf.write(f"    {idx}. {name}{suffix}\n")
        else:
            buf.write("    none\n")

        buf.write("  Non-linear goals:\n")
        if data.nnlgoa:
            ui_goals = _formula_rows_from_ui(formula_vars["goals"])
            for idx in range(1, data.nnlgoa + 1):
                name = idnlgo[idx] if idx < len(idnlgo) else f"GOALS[{idx - 1}]"
                expr = ui_goals[idx - 1][1] if idx - 1 < len(ui_goals) else ""
                suffix = f" = {expr}" if expr else ""
                buf.write(f"    {idx}. {name}{suffix}\n")
        else:
            buf.write("    none\n")

        raw_blocks = sorted((getattr(data, "blocks_raw", {}) or {}).keys())
        if raw_blocks:
            buf.write(f"  Raw DAT blocks: {', '.join(raw_blocks)}\n")
        if source_kind == "py":
            if loaded_problem.get("custom_usrset"):
                buf.write("  Run formulas: Python module USRSET()\n")
            else:
                buf.write("  Run formulas: UI formula rows\n")

    def _initial_value_context():
        values = {}
        for name, _xmin, _xmax, val in _validated_variable_rows():
            values[name] = val
            values[name.upper()] = val
            values[name.lower()] = val
        return values

    def _preview_formulas():
        buf = io.StringIO()
        code = 0
        try:
            values = _initial_value_context()
            if not values:
                raise ValueError("Create a New Project or load a DAT file first so variables are available.")
            buf.write("Formula preview using each variable's Initial value.\n\n")
            buf.write("Variables:\n")
            for name, xmin, xmax, xguess in _validated_variable_rows():
                buf.write(f"  {name} = {xguess:g}  [{xmin:g}, {xmax:g}]\n")

            buf.write("\nAnalysis values:\n")
            for name, expr in _formula_rows_from_ui(formula_vars["analysis"]):
                if not name and not expr:
                    continue
                if not name or not expr:
                    raise ValueError("Each analysis row needs both a name and a formula/value.")
                val = _safe_eval_formula(expr, values)
                values[name] = val
                values[name.upper()] = val
                values[name.lower()] = val
                buf.write(f"  {name} = {val}\n")

            buf.write("\nLinear constraints:\n")
            for name, lhs, sign, rhs in _linear_rows_from_ui(formula_vars["linear"]):
                if not (name or lhs or rhs):
                    continue
                if not lhs or not rhs:
                    raise ValueError("Each linear constraint needs a left side and RHS.")
                buf.write(f"  {name or 'LINCON'}: {_safe_eval_formula(lhs, values)} {_sign_label(sign)} {float(rhs)}\n")

            buf.write("\nLinear goals:\n")
            for name, expr, target in _linear_goal_rows_from_ui():
                if not (name or expr or target):
                    continue
                if not expr or not target:
                    raise ValueError("Each linear goal needs a formula and target.")
                buf.write(f"  {name or 'LINGOL'}: {_safe_eval_formula(expr, values)} target {float(target)}\n")

            buf.write("\nNonlinear constraints:\n")
            for name, expr, sign, target in _constraint_rows_from_ui():
                if not expr:
                    buf.write(f"  {name or 'CONSTR'} = blank\n")
                    continue
                expr_val = _safe_eval_formula(expr, values)
                target_val = _safe_eval_formula(target, values)
                internal_val = target_val - expr_val if sign == "LE" else expr_val - target_val
                buf.write(
                    f"  {name or 'CONSTR'}: {expr_val:g} {_sign_label(sign)} {target_val:g} "
                    f"(internal value {internal_val:g})\n"
                )

            buf.write("\nNon-linear goals:\n")
            for name, expr in _formula_rows_from_ui(formula_vars["goals"]):
                if not expr:
                    buf.write(f"  {name or 'GOALS'} = blank\n")
                    continue
                buf.write(f"  {name or 'GOALS'} = {_safe_eval_formula(expr, values)}\n")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")
        _show_output(buf.getvalue(), code)

    def _formula_usrset_from_ui():
        variable_names = [name.get().strip() for name, *_rest in formula_vars["variables"]]
        return make_formula_usrset(
            variable_names,
            _formula_rows_from_ui(formula_vars["analysis"]),
            _ordered_constraint_rows_from_ui(),
            _formula_rows_from_ui(formula_vars["goals"]),
        )

    def _has_ui_usrset_formulas():
        rows = formula_vars["constraints"] + formula_vars["goals"]
        return any(row[1].get().strip() for row in rows)

    def _usrset_for_run():
        if loaded_problem.get("custom_usrset") and loaded_problem.get("usrset") is not None:
            return loaded_problem["usrset"]
        return _formula_usrset_from_ui()

    def _validate_ready_for_run():
        if not formula_vars["variables"]:
            raise ValueError("Create a New Project or load a DAT file first.")
        _validated_variable_rows()
        if loaded_problem.get("custom_usrset"):
            return
        for section_name, rows in (
            ("Non-linear constraints", formula_vars["constraints"]),
            ("Non-linear goals", formula_vars["goals"]),
        ):
            for idx, row in enumerate(rows):
                name_var, expr_var = row[0], row[1]
                if not expr_var.get().strip():
                    label = name_var.get().strip() or f"row {idx + 1}"
                    raise ValueError(f"{section_name}: {label} needs a formula before Save or Run.")
        _preview_formulas()
        preview_text = out_text.get("1.0", "end")
        if "[ERROR]" in preview_text:
            raise ValueError("Formula preview has an error. Fix it before Run.")

    def _validate_ready_for_save():
        if not formula_vars["variables"]:
            raise ValueError("Create a New Project or load a DAT file first.")
        _validated_variable_rows()
        if loaded_problem.get("custom_usrset") and not loaded_problem.get("has_formula_metadata") and not _has_ui_usrset_formulas():
            raise ValueError(
                "This Python file uses custom USRSET() code and has no displayable formulas. "
                "Fill the formula rows first before saving it as a GUI-editable project."
            )

    def _data_from_ui():
        if loaded_problem["data"] is not None:
            data = copy.deepcopy(loaded_problem["data"])
        else:
            dat_path = Path(dat_path_var.get().strip() or "press.dat")
            data = read_alpdat(str(dat_path))
            _validate_loaded_data(data, str(dat_path))
            loaded_problem["path"] = dat_path
            loaded_problem["data"] = data
            loaded_problem["name"] = dat_path.stem
            loaded_problem["usrset"] = None
            loaded_problem["source_kind"] = "dat"
            loaded_problem["has_formula_metadata"] = False
            loaded_problem["custom_usrset"] = False

        title = project_title_var.get().strip()
        if title:
            data.ptitles = ["Problem Title", f"    {title}"]

        rebuilt_variables = []
        for idx, (name, xmin, xmax, xguess) in enumerate(_validated_variable_rows(), start=1):
            old_var = data.variables[idx - 1] if idx - 1 < len(data.variables) else None
            vtype = old_var.vtype if old_var else "R"
            rebuilt_variables.append(
                VariableDef(
                    idx,
                    name,
                    vtype,
                    xmin,
                    xmax,
                    xguess,
                )
            )
        data.variables = rebuilt_variables
        data.nrelv = len(rebuilt_variables)
        data.ndisv = 0
        data.nvsel = 0
        data.nvint = 0
        data.ndesv = len(rebuilt_variables)

        var_names = [str(v.name).strip() for v in data.variables]
        sign_codes = {"LE": 1, "EQ": 2, "GE": 3}

        def build_linear_exprs(rows, default_prefix, default_sign, row_kind):
            exprs = []
            for idx, (name, lhs, sign, rhs) in enumerate(_linear_rows_from_ui(rows), start=1):
                if not (name or lhs or rhs):
                    continue
                if not lhs or not rhs:
                    raise ValueError(f"Each {row_kind} needs a left side and RHS.")
                sign = sign if sign in sign_codes else default_sign
                terms = _linear_terms_from_formula(lhs, var_names)
                exprs.append(
                    LinearExpr(
                        name=name or f"{default_prefix}{idx}",
                        nterms=len(terms),
                        terms_raw=[f"({i},{c:g})" for i, c in terms],
                        terms=terms,
                        sign_raw=sign,
                        sign_code=sign_codes[sign],
                        rhs=float(rhs),
                    )
                )
            return exprs

        lin_constraints = build_linear_exprs(formula_vars["linear"], "lin", "LE", "linear constraint")
        data.lin_constraints = lin_constraints
        data.nlinco = len(lin_constraints)

        lin_goals = []
        for idx, (name, expr, target) in enumerate(_linear_goal_rows_from_ui(), start=1):
            if not (name or expr or target):
                continue
            if not expr or not target:
                raise ValueError("Each linear goal needs a formula and target.")
            terms = _linear_terms_from_formula(expr, var_names)
            lin_goals.append(
                LinearExpr(
                    name=name or f"lingo{idx}",
                    nterms=len(terms),
                    terms_raw=[f"({i},{c:g})" for i, c in terms],
                    terms=terms,
                    sign_raw="",
                    sign_code=0,
                    rhs=float(target),
                )
            )
        data.lin_goals = lin_goals
        data.nlingo = len(lin_goals)

        constraint_rows = _ordered_constraint_rows_from_ui()
        goal_rows = _formula_rows_from_ui(formula_vars["goals"])
        data.nnlinq = sum(1 for _name, _expr, sign, _target in constraint_rows if sign != "EQ")
        data.nnlequ = sum(1 for _name, _expr, sign, _target in constraint_rows if sign == "EQ")
        data.nnlcon = data.nnlinq + data.nnlequ
        data.nnlgoa = len(goal_rows)
        data.nnltot = data.nnlcon + data.nnlgoa
        data.ndevar = 2 * (data.nlingo + data.nnlgoa)
        data.blocks_raw["NLINCO"] = [
            f"{(name or f'con{i}')}  {i} : nonlinear constraint {i}"
            for i, (name, _expr, _sign, _target) in enumerate(constraint_rows, start=1)
        ]
        data.blocks_raw["NLINGO"] = [
            f"{(name or f'goal{i}')} {i} : nonlinear goal {i}"
            for i, (name, _expr) in enumerate(goal_rows, start=1)
        ]
        data.blocks_raw.pop("XPLORE", None)

        weights = [p for p in re.split(r"[,\s]+", goal_weights_var.get().strip()) if p]
        if weights:
            ngoals = data.nlingo + data.nnlgoa
            if len(weights) != ngoals:
                raise ValueError(f"Goal weights needs {ngoals} numbers, such as: 0.3 0.7")
            terms = []
            for i, weight in enumerate(weights, start=1):
                terms.append(f"(-{i},{float(weight):g})")
            data.blocks_raw["DEVFUN"] = [
                "   1    : level",
                f"   1 {ngoals}  : level 1 terms",
                " ".join(terms),
            ]
        return data

    def _new_project_from_inputs():
        buf = io.StringIO()
        code = 0
        try:
            nvars = _parse_count(new_vars_var.get(), "New variables", 1)
            ncons = _parse_count(new_cons_var.get(), "New constraints", 0)
            ngoals = _parse_count(new_goals_var.get(), "New goals", 0)
            data = _new_blank_alpdata(project_title_var.get(), nvars, ncons, ngoals)
            name = re.sub(r"\W+", "_", project_title_var.get().strip()).strip("_") or "new_problem"
            loaded_problem["path"] = None
            loaded_problem["data"] = data
            loaded_problem["name"] = name
            loaded_problem["usrset"] = None
            loaded_problem["source_kind"] = "new"
            loaded_problem["has_formula_metadata"] = True
            loaded_problem["custom_usrset"] = False
            dat_path_var.set(f"generated_{name}.dat")
            _populate_formula_panel(data_override=data)
            _refresh_problem_status()
            formula_tabs.select(formula_tab)
            buf.write("New project created in the UI.\n")
            buf.write("No DAT file was required.\n")
            buf.write(f"Variables: {nvars}\n")
            buf.write(f"Non-linear constraints: {ncons}\n")
            buf.write(f"Non-linear goals: {ngoals}\n")
            buf.write("\nNext steps:\n")
            buf.write("  1. Rename variables and set Min/Max/Initial.\n")
            buf.write("  2. Fill Analysis, CONSTR, and GOALS formulas.\n")
            buf.write("  3. Preview Formulas, Save Python Project, then Run.\n")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")
        _show_output(buf.getvalue(), code)

    def _browse_dat_file():
        path = filedialog.askopenfilename(
            title="Load DSIDES DAT file",
            filetypes=[("DSIDES DAT files", "*.dat *.DAT"), ("All files", "*.*")],
        )
        if not path:
            return
        dat_path_var.set(path)
        _load_dat_path(path)

    def _browse_py_file():
        path = filedialog.askopenfilename(
            title="Load DSIDES Python problem file",
            filetypes=[("Python files", "*.py"), ("All files", "*.*")],
        )
        if not path:
            return
        py_path_var.set(path)
        _load_py_path(path)

    def _load_dat_path(path_text):
        buf = io.StringIO()
        code = 0
        try:
            path = Path(str(path_text).strip() or "press.dat")
            data = read_alpdat(path)
            _validate_loaded_data(data, str(path))
            loaded_problem["path"] = path
            loaded_problem["data"] = data
            loaded_problem["name"] = path.stem
            loaded_problem["usrset"] = None
            loaded_problem["source_kind"] = "dat"
            loaded_problem["has_formula_metadata"] = False
            loaded_problem["custom_usrset"] = False
            dat_path_var.set(str(path))
            _populate_formula_panel(data_override=data)
            _refresh_problem_status()
            buf.write("DAT file loaded.\n")
            buf.write(f"Input: {path}\n")
            buf.write(f"Variables: {data.ndesv}\n")
            buf.write(f"Non-linear constraints: {data.nnlcon}\n")
            buf.write(f"Non-linear goals: {data.nnlgoa}\n")
            _write_loaded_details(buf, data, "dat")
            buf.write("\nNext steps:\n")
            buf.write("  1. Review variables and bounds.\n")
            buf.write("  2. Fill formulas for CONSTR and GOALS.\n")
            buf.write("  3. Click Preview Formulas before Run.\n")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")
        _show_output(buf.getvalue(), code)

    def _load_py_path(path_text):
        buf = io.StringIO()
        code = 0
        try:
            path_text = str(path_text).strip()
            if not path_text:
                raise ValueError("Choose a Python problem file first.")
            path = Path(path_text)
            path = path.resolve()
            if not path.exists():
                raise FileNotFoundError(path)

            module_name = f"_dsides_gui_loaded_{path.stem}_{abs(hash(str(path)))}"
            spec = importlib.util.spec_from_file_location(module_name, path)
            if spec is None or spec.loader is None:
                raise ValueError(f"Cannot load Python module: {path}")
            mod = importlib.util.module_from_spec(spec)
            sys.modules[module_name] = mod
            spec.loader.exec_module(mod)

            get_data = getattr(mod, "get_alpdata", None)
            usrset = getattr(mod, "USRSET", None)
            if get_data is None or usrset is None:
                raise ValueError("Python problem file must define get_alpdata() and USRSET().")
            data = get_data()
            _validate_loaded_data(data, str(path))
            analysis_rows = getattr(mod, "_ANALYSIS_ROWS", None)
            constraint_rows = getattr(mod, "_CONSTRAINT_ROWS", None)
            goal_rows = getattr(mod, "_GOAL_ROWS", None)
            has_formula_metadata = (
                analysis_rows is not None
                or constraint_rows is not None
                or goal_rows is not None
            )
            custom_usrset = getattr(usrset, "__name__", "") != "_usrset"

            loaded_problem["path"] = Path(getattr(mod, "_DAT_FILE", "")) if getattr(mod, "_DAT_FILE", None) else None
            loaded_problem["data"] = data
            loaded_problem["name"] = path.stem
            loaded_problem["usrset"] = usrset
            loaded_problem["source_kind"] = "py"
            loaded_problem["has_formula_metadata"] = has_formula_metadata
            loaded_problem["custom_usrset"] = custom_usrset
            py_path_var.set(str(path))
            if loaded_problem["path"]:
                dat_path_var.set(str(loaded_problem["path"]))

            _populate_formula_panel(data_override=data)

            if analysis_rows is not None:
                _clear_grid(analysis_grid)
                formula_vars["analysis"] = []
                for name, expr in analysis_rows:
                    _add_formula_row(analysis_grid, formula_vars["analysis"], name, expr)
            if constraint_rows is not None:
                _clear_grid(constraint_grid)
                formula_vars["constraints"] = []
                for row in constraint_rows:
                    if len(row) >= 4:
                        name, expr, sign, target = row[:4]
                    else:
                        name, expr = row[:2]
                        sign, target = "GE", "0"
                    _add_constraint_row(name, expr, sign, target)
            if goal_rows is not None:
                _clear_grid(goal_grid)
                formula_vars["goals"] = []
                for name, expr in goal_rows:
                    _add_formula_row(goal_grid, formula_vars["goals"], name, expr)
            _refresh_problem_status()

            buf.write("Python problem file loaded.\n")
            buf.write(f"Input: {path}\n")
            if loaded_problem["path"]:
                buf.write(f"DAT file: {loaded_problem['path']}\n")
            buf.write(f"Variables: {data.ndesv}\n")
            buf.write(f"Non-linear constraints: {len(formula_vars['constraints'])}\n")
            buf.write(f"Non-linear goals: {len(formula_vars['goals'])}\n")
            if loaded_problem.get("custom_usrset"):
                buf.write("USRSET: using function from Python module\n")
            else:
                buf.write("USRSET: using editable UI formula rows\n")
            if not has_formula_metadata:
                buf.write("Formula display: none found in this Python file; add _ANALYSIS_ROWS, _CONSTRAINT_ROWS, and _GOAL_ROWS to show formulas.\n")
            elif custom_usrset:
                buf.write("Formula display: shown for review; Run still uses the Python USRSET().\n")
            else:
                buf.write("Formula display: shown and editable; Run uses these UI formula rows.\n")
            _write_loaded_details(buf, data, "py")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")
        _show_output(buf.getvalue(), code)

    def _save_generated_files():
        buf = io.StringIO()
        code = 0
        try:
            _validate_ready_for_save()
            data = _data_from_ui()
            base_name = project_title_var.get().strip() or loaded_problem["name"] or Path(dat_path_var.get().strip() or "problem").stem
            base_name = re.sub(r"\W+", "_", base_name).strip("_") or "problem"
            if base_name.startswith("generated_"):
                base_name = base_name.removeprefix("generated_")

            variable_names = [name.get().strip() for name, *_rest in formula_vars["variables"]]
            analysis_rows = _formula_rows_from_ui(formula_vars["analysis"])
            constraint_rows = _ordered_constraint_rows_from_ui()
            goal_rows = _formula_rows_from_ui(formula_vars["goals"])

            module_name = f"generated_{base_name}"
            py_path = Path.cwd() / f"{module_name}.py"

            py_path.write_text(
                _problem_module_source(data, variable_names, analysis_rows, constraint_rows, goal_rows),
                encoding="utf-8",
            )

            loaded_problem["path"] = None
            loaded_problem["data"] = data
            loaded_problem["name"] = module_name
            loaded_problem["usrset"] = None
            loaded_problem["source_kind"] = "generated"
            loaded_problem["has_formula_metadata"] = True
            loaded_problem["custom_usrset"] = False
            py_path_var.set(str(py_path))
            _refresh_problem_status()
            buf.write("Generated Python project saved.\n")
            buf.write(f"Python module: {py_path}\n")
            buf.write(f"Problem switched to: {module_name}\n")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")

        out_text.delete("1.0", "end")
        out_text.insert("1.0", buf.getvalue())
        out_text.insert("end", f"\nExit code: {code}\n")

    def _run():
        buf = io.StringIO()
        code = 0
        latest_run["files"] = []
        latest_run["source_dir"] = None
        try:
            save_results_button.configure(state="disabled")
        except NameError:
            pass
        try:
            with contextlib.redirect_stdout(buf):
                _validate_ready_for_run()
                temp_dir = Path(tempfile.mkdtemp(prefix="dsides_run_"))
                output_name = Path(output_var.get().strip() or "ALPOUT.DAT").name or "ALPOUT.DAT"
                output_path = temp_dir / output_name
                code = run_alp(
                    str(output_path),
                    quiet_var.get(),
                    loaded_problem["name"] or Path(dat_path_var.get().strip() or "problem").stem,
                    usrset_override=_usrset_for_run(),
                    data_override=_data_from_ui(),
                )
                result_files = [
                    output_path,
                    output_path.parent / "ALPPPC.DAT",
                    output_path.parent / "ALPPPI.DAT",
                ]
                latest_run["files"] = [p for p in result_files if p.exists()]
                latest_run["source_dir"] = output_path.parent
                if code == 0:
                    buf.write("\nResults are ready. Click Save Results to choose a folder.\n")
                    save_results_button.configure(state="normal")
        except Exception as exc:
            code = 1
            buf.write(f"[ERROR] {exc}\n")

        out_text.delete("1.0", "end")
        out_text.insert("1.0", buf.getvalue())
        out_text.insert("end", f"\nExit code: {code}\n")

    def _save_latest_results():
        if not latest_run["files"]:
            messagebox.showinfo("Save Results", "Run DSIDES first, then save the generated result files.")
            return
        folder = filedialog.askdirectory(title="Choose a folder for DSIDES results")
        if not folder:
            return

        dest_dir = Path(folder)
        saved = []
        try:
            dest_dir.mkdir(parents=True, exist_ok=True)
            for src in latest_run["files"]:
                src_path = Path(src)
                if src_path.exists():
                    dest_path = dest_dir / src_path.name
                    shutil.copy2(src_path, dest_path)
                    saved.append(dest_path)
        except Exception as exc:
            messagebox.showerror("Save Results", f"Could not save results:\n{exc}")
            return

        if not saved:
            messagebox.showwarning("Save Results", "No result files were found to save.")
            return

        out_text.insert("end", "\nSaved result files:\n")
        for path in saved:
            out_text.insert("end", f"  {path}\n")
        messagebox.showinfo("Save Results", f"Saved {len(saved)} result file(s).")

    btns = ttk.Frame(frm)
    btns.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(10, 0))
    ttk.Button(btns, text="Preview Formulas", command=_preview_formulas).pack(side="left", padx=(8, 0))
    ttk.Button(btns, text="Run", command=_run).pack(side="left")
    save_results_button = ttk.Button(btns, text="Save Results", command=_save_latest_results, state="disabled")
    save_results_button.pack(side="left", padx=(8, 0))
    ttk.Button(btns, text="Save as GUI-editable Python", command=_save_generated_files).pack(side="left", padx=(8, 0))
    ttk.Button(btns, text="Clear Output", command=lambda: out_text.delete("1.0", "end")).pack(side="left", padx=(8, 0))
    ttk.Label(btns, textvariable=run_source_var, foreground="#555555").pack(side="left", padx=(12, 0))
    ttk.Button(btns, text="Exit", command=root.destroy).pack(side="right")

    try:
        data = _new_blank_alpdata(
            project_title_var.get(),
            int(float(new_vars_var.get())),
            int(float(new_cons_var.get())),
            int(float(new_goals_var.get())),
        )
        loaded_problem["data"] = data
        loaded_problem["name"] = "new_dsides_problem"
        loaded_problem["usrset"] = None
        loaded_problem["source_kind"] = "new"
        loaded_problem["has_formula_metadata"] = True
        loaded_problem["custom_usrset"] = False
        _populate_formula_panel(data_override=data)
        _refresh_problem_status()
    except Exception:
        _populate_formula_panel()
        _refresh_problem_status()

    root.mainloop()
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="dsides",
        description="DSIDES integrated launcher (ALP / export / select).",
    )
    parser.add_argument(
        "--no-wait",
        action="store_true",
        help="Do not wait for Enter before exiting (Windows-friendly default is to wait).",
    )
    parser.add_argument(
        "--gui",
        action="store_true",
        help="Open a simple GUI launcher page.",
    )
    sub = parser.add_subparsers(dest="command")

    p_alp = sub.add_parser("alp", help="Run DSIDES main optimization (ALP).")
    p_alp.add_argument("--output", default="ALPOUT.DAT", help="Text output log path.")
    p_alp.add_argument("--quiet", action="store_true", help="Suppress console trace.")
    p_alp.add_argument("--problem", default="press", help="Problem module to run.")

    p_exp = sub.add_parser("export", help="Run postprocessor export (ALPEXP).")
    p_exp.add_argument("--ppc", default="ALPPPC.DAT", help="ALPPPC path.")
    p_exp.add_argument("--ppi", default="ALPPPI.DAT", help="ALPPPI path.")
    p_exp.add_argument("--out", default="ALPEXP.DAT", help="ALPEXP output path.")

    p_sel = sub.add_parser("select", help="Run selection module.")
    p_sel.add_argument("--input", default="selinp.json", help="Selection input JSON path.")
    p_sel.add_argument("--no-print", action="store_true", help="Disable detailed selection printout.")
    p_sel.add_argument("--no-sense", action="store_true", help="Disable sensitivity analysis.")

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.gui:
        return run_gui()

    # If user runs DSIDES.exe without subcommands, open GUI chooser by default.
    if args.command is None:
        return run_gui()

    # Default command: ALP, similar to legacy expectation of running the main executable.
    if args.command == "alp":
        out = getattr(args, "output", "ALPOUT.DAT")
        quiet = bool(getattr(args, "quiet", False))
        problem = getattr(args, "problem", "press")
        return run_alp(output_path=out, quiet=quiet, problem=problem)

    if args.command == "export":
        return run_export(ppc_path=args.ppc, ppi_path=args.ppi, output_path=args.out)

    if args.command == "select":
        return run_select(
            idfile=args.input,
            print_output=(not args.no_print),
            run_sensitivity=(not args.no_sense),
        )

    parser.print_help()
    return 2


if __name__ == "__main__":
    code = 0
    try:
        code = main()
    except Exception as exc:
        msg = f"[ERROR] {exc}"
        print(msg)
        try:
            log_path = Path(sys.executable).with_name("DSIDES_error.log")
            log_path.write_text(msg + "\n", encoding="utf-8")
        except Exception:
            pass
        code = 1
    finally:
        # Keep console open when launched by double-click on Windows.
        if os.name == "nt":
            argv_now = sys.argv[1:]
            no_wait = "--no-wait" in argv_now
            used_gui = ("--gui" in argv_now) or (len(argv_now) == 0)
            if (not no_wait) and (not used_gui):
                try:
                    input("Press Enter to exit...")
                except EOFError:
                    pass
    sys.exit(code)
