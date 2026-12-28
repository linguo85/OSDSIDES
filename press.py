"""
C+
C***********************************************************************
C
C Program PRESS
C
C Purpose: PRESS dataset adapters and run-time integration helpers.
C
C***********************************************************************
C-
"""
import math

from alpdat import ALPData, VariableDef, LinearExpr


DEFAULT_USRSET_PARAMS = {
    "sf": 2.0,
    "sigy": 26000.0,
    "pressure": 1000.0,
    "volume_base": 30000.0,
    "min_thickness": 0.25,
}


def get_alpdata() -> ALPData:
    d = ALPData()

    d.ptitles = [
        "Problem Title",
        "    Design of a Pressure Vessel                                                 ",
    ]

    d.nrelv = 3
    d.ndisv = 0
    d.nvsel = 0
    d.nvint = 0
    d.ndesv = 3
    d.lvdisc = False

    d.variables = [
        VariableDef(1, "thick", "R", 0.2500, 2.000, 2.0),
        VariableDef(2, "rad", "R", 6.0000, 24.000, 24.0),
        VariableDef(3, "length", "R", 0.0000, 48.000, 2.0),
    ]

    d.nlinco = 3
    d.nnlinq = 2
    d.nnlequ = 0
    d.nlingo = 0
    d.nnlgoa = 2
    d.nnltot = d.nnlinq + d.nnlgoa
    d.nnlcon = d.nnlinq
    d.ndevar = d.nnltot

    d.lin_constraints = [
        LinearExpr(
            name="maxlen",
            nterms=3,
            terms_raw=["(1,2.0)", "(2,2.0)", "(3,1.0)"],
            terms=[(1, 2.0), (2, 2.0), (3, 1.0)],
            sign_raw="LE",
            sign_code=1,
            rhs=60.0,
        ),
        LinearExpr(
            name="maxhei",
            nterms=2,
            terms_raw=["(1,1.0)", "(2,1.0)"],
            terms=[(1, 1.0), (2, 1.0)],
            sign_raw="LE",
            sign_code=1,
            rhs=12.0,
        ),
        LinearExpr(
            name="ratrel",
            nterms=2,
            terms_raw=["(1,-5.0)", "(2,1.0)"],
            terms=[(1, -5.0), (2, 1.0)],
            sign_raw="GE",
            sign_code=3,
            rhs=0.0,
        ),
    ]

    d.lin_goals = []

    d.blocks_raw = {
        "DEVFUN": [
            "   1    : level",
            "   1 2  : level 1, 2 terms",
            "  (-1,0.3) (-2,0.70)",
        ],
        "STOPCR": [
            "1  0  50  0.0005  0.0005",
        ],
        "NLINCO": [
            "sphstr  4 : Sress in spherical section",
            "cylstr  5 : Stress in cylindrical section",
        ],
        "NLINGO": [
            "maxvol 1  : max volume goal",
            "minthi 2  : min thickness goal",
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
    #
    #
    #      SUBROUTINE USRINP (NDESV, NINP, NOUT, DESVAR)
    #
    #***  DUMMY ROUTINE.  Not used.
    #
    return


def USROUT(NDESV, NOUT, DESVAR, LCONDF, LCONSV, LXFEAS):
    #
    #      SUBROUTINE USROUT (NDESV, NOUT, DESVAR, LCONDF, LCONSV, LXFEAS)
    #
    #***  DUMMY ROUTINE.  Not used in the formulation
    #
    return


def USRANA(NDESV, NOUT, DESVAR):
    #
    #      SUBROUTINE USRANA (NDESV, NOUT, DESVAR)
    #
    #***  DUMMY ROUTINE.  Not used in the formulation
    #
    return


def USRMON(NDESV, NDEVAR, NMPRI, NNLCON, NNLGOA, NOUT, DESVAR, DEVVAR, CONDEV, DEVFUN, GVAL):
    #
    #      SUBROUTINE USRMON (NDESV, NDEVAR, NMPRI, NNLCON, NNLGOA, NOUT,
    #     &                   DESVAR, DEVVAR, CONDEV, DEVFUN, GVAL)
    #
    #***  DUMMY ROUTINE.  Not used in the formulation
    #
    return


def make_usrset(params=None):
    cfg = dict(DEFAULT_USRSET_PARAMS)
    if params:
        cfg.update({k: float(v) for k, v in params.items() if k in cfg})

    def _usrset(IPATH, NDESV, MNLNCG, NOUT, DESVAR, CONSTR, GOALS):
        #
        #      SUBROUTINE USRSET (NDESV, NOUT, DESVAR, CONSTR, GOALS)
        #C
        #C     1.0 Set the values of the local design variables (optional)
        #C
        THICK = DESVAR[0]
        RADIUS = DESVAR[1]
        LENGTH = DESVAR[2]
        #C
        #C     2.0 Perform analysis relevant to non-linear constraints and goals
        #C
        DUM = 2.0 * RADIUS * THICK + THICK**2
        #C
        SF = cfg["sf"]
        SIGY = cfg["sigy"]
        P = cfg["pressure"]
        PI = 2.0 * math.acos(0.0)
        #C
        #C     3.0 Evaluate non-linear constraints
        #C
        if (IPATH == 1) or (IPATH == 2):
            #C
            #C        Maximum stress in the spherical section
            #C
            CONSTR[0] = SIGY / SF - P * (RADIUS + 0.5 * THICK) / (2.0 * THICK)
            #C
            #C        Maximum stress in the cylindrical section
            #C
            CONSTR[1] = SIGY / SF - P * (2.0 * RADIUS**2 + DUM) / DUM
            #C
        #C
        #C     4.0 Evaluate non-linear goals
        #C
        if (IPATH == 1) or (IPATH == 3):
            #C
            #C        Volume goal
            #C
            GOALS[0] = (
                4.0 * PI * RADIUS**3 / 3.0 + PI * LENGTH * RADIUS**2
            ) / cfg["volume_base"] - 1.0
            #C
            #C        Thickness goal
            #C
            GOALS[1] = cfg["min_thickness"] / THICK - 1.0
            #C
        #C
        #C     5.0 Return to calling routine
        #C
        return

    return _usrset


def USRSET(IPATH, NDESV, MNLNCG, NOUT, DESVAR, CONSTR, GOALS):
    #
    #      SUBROUTINE USRSET (IPATH, NDESV, MNLNCG, NOUT, DESVAR,
    #     &                   CONSTR, GOALS)
    #C
    #C---------------------------------------
    #C     Arguments:
    #C---------------------------------------
    #C
    #      INTEGER IPATH, NDESV, MNLNCG, NOUT
    #C
    #      REAL DESVAR(NDESV)
    #      REAL CONSTR(MNLNCG), GOALS(MNLNCG)
    #C
    #C---------------------------------------
    #C     Local variables:
    #C---------------------------------------
    #C
    #      REAL THICK, RADIUS, LENGTH, DUM, SF, SIGY, P, PI
    #C
    #C
    #C
    #C     1.0 Set the values of the local design variables (optional)
    #C
    THICK  = DESVAR[0]
    RADIUS = DESVAR[1]
    LENGTH = DESVAR[2]
    #C
    #C     2.0 Perform analysis relevant to non-linear constraints and goals
    #C
    DUM = 2.0 * RADIUS * THICK + THICK**2
    #C
    SF   = DEFAULT_USRSET_PARAMS["sf"]
    SIGY = DEFAULT_USRSET_PARAMS["sigy"]
    P    = DEFAULT_USRSET_PARAMS["pressure"]
    PI   = 2.0 * math.acos(0.0)
    #C
    #C     3.0 Evaluate non-linear constraints
    #C
    if (IPATH == 1) or (IPATH == 2):
        #C
        #C        Maximum stress in the spherical section
        #C
        CONSTR[0] = SIGY / SF - P * (RADIUS + 0.5 * THICK) / (2.0 * THICK)
        #C
        #C        Maximum stress in the cylindrical section
        #C
        CONSTR[1] = SIGY / SF - P * (2.0 * RADIUS**2 + DUM) / DUM
        #C
    #C
    #C     4.0 Evaluate non-linear goals
    #C
    if (IPATH == 1) or (IPATH == 3):
        #C
        #C        Volume goal
        #C
        GOALS[0] = (4.0 * PI * RADIUS**3 / 3.0 + PI * LENGTH * RADIUS**2) / \
                  DEFAULT_USRSET_PARAMS["volume_base"] - 1.0
        #C
        #C        Thickness goal
        #C
        GOALS[1] = DEFAULT_USRSET_PARAMS["min_thickness"] / THICK - 1.0
        #C
    #C
    #C     5.0 Return to calling routine
    #C
    return


def USRLIN(MLINCG, NDESV, NLINCO, NLINGO, NOUT, DESVAR, COFLIN, RHSLIN):
    #
    #      SUBROUTINE USRLIN (MLINCG, NDESV, NLINCO, NLINGO, NOUT,
    #     &                   DESVAR, COFLIN, RHSLIN)
    #C
    #C***  DUMMY ROUTINE.  Not used in the formulation
    #C
    return

