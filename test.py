"""
C+
C***********************************************************************
C
C Program TEST
C
C Purpose: Robust test problem adapter converted from
C          ProblemFormulationRobustTestproblem.docx
C
C***********************************************************************
C-
"""
from __future__ import annotations

import math

from alpdat import ALPData, VariableDef


# Polynomial coefficients from the Word document:
# f(x) = sum_{i=1..9} a_i * (x - 900)^(i-1)
_A = [
    -659.23,
    190.22,
    -17.802,
    0.82691,
    -0.021885,
    0.0003463,
    -3.2446e-6,
    1.6606e-8,
    -3.5757e-11,
]

_XMIN = 910.0
_XMAX = 976.0
_URL = 40.0
_DELTA_X = 4.0
_NUM_TARGET = 30.0
_DY_TARGET = 0.7
_SMALL = 1.0e-12
_W1 = 0.1
_W2 = 0.9

_POLY_FX = (
    "-659.23 + 190.22*t + -17.802*t**2 + 0.82691*t**3 + "
    "-0.021885*t**4 + 0.0003463*t**5 + -3.2446e-6*t**6 + "
    "1.6606e-8*t**7 + -3.5757e-11*t**8"
)
_POLY_FM = _POLY_FX.replace("t", "tm")
_POLY_FP = _POLY_FX.replace("t", "tp")

_ANALYSIS_ROWS = [
    ("t", "X - 900.0"),
    ("fx", _POLY_FX),
    ("xm", "max(910.0, X - 4.0)"),
    ("xp", "min(976.0, X + 4.0)"),
    ("tm", "xm - 900.0"),
    ("tp", "xp - 900.0"),
    ("fm", _POLY_FM),
    ("fp", _POLY_FP),
    ("mu_f", "fx"),
    ("delta_y_f", "sqrt(max((1.0/12.0)*(fx-fm)**2 + (1.0/12.0)*(fx-fp)**2 + (1.0/48.0)*(fm-fp)**2, 0.0))"),
]
_CONSTRAINT_ROWS = [
    ("f_url", "40.0 - fx"),
]
_GOAL_ROWS = [
    ("numgap", "(40.0 - mu_f) / 30.0 - 1.0"),
    ("mindymp", "0.7 / max(delta_y_f, 1.0e-12) - 1.0"),
]


def _poly_f(x: float) -> float:
    t = x - 900.0
    return sum(a * (t ** i) for i, a in enumerate(_A))


def _estimate_mu_delta(fx: float, x: float) -> tuple[float, float]:
    """
    Section 4.4 / Eq.4.6 multiple-point variance estimation.
    """
    mu_f = fx
    xm = max(_XMIN, x - _DELTA_X)
    xp = min(_XMAX, x + _DELTA_X)
    fm = _poly_f(xm)
    fp = _poly_f(xp)
    v = (1.0 / 12.0) * (fx - fm) ** 2 + (1.0 / 12.0) * (fx - fp) ** 2 + (1.0 / 48.0) * (fm - fp) ** 2
    delta_y = math.sqrt(max(v, 0.0))
    return mu_f, max(delta_y, _SMALL)


def get_alpdata() -> ALPData:
    d = ALPData()

    d.ptitles = [
        "Problem Title",
        "    Robust Test Problem (from Word formulation)                                ",
    ]

    d.nrelv = 1
    d.ndisv = 0
    d.nvsel = 0
    d.nvint = 0
    d.ndesv = 1
    d.lvdisc = False

    d.variables = [
        VariableDef(1, "x", "R", _XMIN, _XMAX, 943.0),
    ]

    # Section 4.4 (separate goals with multiple-point variance):
    #   constraint: f(x) < 40
    #   goal 1: maximize URL - f(x), target 30
    #   goal 2: minimize Delta y_MP(x), target 0.7
    d.nlinco = 0
    d.nnlinq = 1
    d.nnlequ = 0
    d.nlingo = 0
    d.nnlgoa = 2
    d.nnltot = d.nnlinq + d.nnlgoa
    d.nnlcon = d.nnlinq
    d.ndevar = d.nnltot

    d.lin_constraints = []
    d.lin_goals = []

    d.blocks_raw = {
        "DEVFUN": [
            "   1    : level",
            "   1 2  : level 1, 2 terms",
            f"  (-1,{_W1}) (-2,{_W2})",
        ],
        "STOPCR": [
            "1  0  50  0.0005  0.0005",
        ],
        "NLINCO": [
            "f_url   1 : f(x) upper bound (URL=40)",
        ],
        "NLINGO": [
            "numgap  1 : maximize URL-f(x)",
            "mindymp 2 : minimize Delta y_MP(x)",
        ],
        "ALPOUT": [
            "     1   1   1   0   0   0   0   0  1  1",
        ],
        "USRMOD": [
            "    1   0   0   0",
        ],
        "OPTIMP": [
            "    -0.05   0.5  0.005",
        ],
    }

    return d


def USRINP(NDESV, NINP, NOUT, DESVAR):
    return


def USROUT(NDESV, NOUT, DESVAR, LCONDF, LCONSV, LXFEAS):
    return


def USRANA(NDESV, NOUT, DESVAR):
    return


def USRMON(NDESV, NDEVAR, NMPRI, NNLCON, NNLGOA, NOUT, DESVAR, DEVVAR, CONDEV, DEVFUN, GVAL):
    return


def USRSET(IPATH, NDESV, MNLNCG, NOUT, DESVAR, CONSTR, GOALS):
    x = DESVAR[0]

    fx = _poly_f(x)
    mu_f, delta_y_f = _estimate_mu_delta(fx, x)
    dci_mp = (_URL - mu_f) / max(delta_y_f, _SMALL)

    # Nonlinear constraints
    if (IPATH == 1) or (IPATH == 2):
        # Constraint from formulation text: f(x) < 40
        # Store as g(x) = URL - f(x) >= 0.
        CONSTR[0] = _URL - fx

    # Nonlinear goals
    if (IPATH == 1) or (IPATH == 3):
        # G1 (maximize): (URL - f(x)) / 30 + d1^- - d1^+ = 1
        GOALS[0] = (_URL - mu_f) / _NUM_TARGET - 1.0
        # G2 (minimize): 0.7 / Delta y + d2^- - d2^+ = 1
        GOALS[1] = _DY_TARGET / delta_y_f - 1.0

    return


def USRLIN(MLINCG, NDESV, NLINCO, NLINGO, NOUT, DESVAR, COFLIN, RHSLIN):
    return


def quick_check(x: float) -> dict[str, float]:
    """Small helper to inspect model values at a chosen x."""
    fx = _poly_f(x)
    mu_f, delta_y_f = _estimate_mu_delta(fx, x)
    dci_mp = (_URL - mu_f) / max(delta_y_f, _SMALL)
    return {
        "x": x,
        "f": fx,
        "mu_f": mu_f,
        "delta_y_f": delta_y_f,
        "dci_mp": dci_mp,
        "constraint_g": _URL - fx,
        "goal_g1_numgap": (_URL - mu_f) / _NUM_TARGET - 1.0,
        "goal_g2_mindymp": _DY_TARGET / delta_y_f - 1.0,
    }
