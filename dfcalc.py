"""
C+
C***********************************************************************
C
C Subroutine DFCALC
C
C Purpose: Evaluate deviation function, violations, and nonlinear responses.
C
C***********************************************************************
C-
"""
from alplim import VLINCO


def _devcal_1based(NDESV, NLINCO, NLINGO, NNLCON, NNLGOA, DESVAR, COFLIN, RHSLIN, GVAL, DEVVAR):
    # Linear goals
    if NLINGO > 0:
        IRV = 0
        for NC in range(NLINCO + 1, NLINCO + NLINGO + 1):
            GSUM = -RHSLIN[NC]
            for I in range(1, NDESV + 1):
                GSUM += COFLIN[NC][I] * DESVAR[I]
            if GSUM < 0.0:
                DEVVAR[IRV + 1] = -GSUM
                DEVVAR[IRV + 2] = 0.0
            else:
                DEVVAR[IRV + 1] = 0.0
                DEVVAR[IRV + 2] = GSUM
            IRV += 2

    # Nonlinear goals
    if NNLGOA > 0:
        IRV = 2 * NLINGO
        for I in range(1, NNLGOA + 1):
            NC = NNLCON + I
            if GVAL[NC] < 0.0:
                DEVVAR[IRV + 1] = -GVAL[NC]
                DEVVAR[IRV + 2] = 0.0
            else:
                DEVVAR[IRV + 1] = 0.0
                DEVVAR[IRV + 2] = GVAL[NC]
            IRV += 2


def _dfncof_val(DFNCOF, j, k):
    """
    Access DFNCOF with tolerance for 0-based/1-based Python inputs.
    """
    try:
        # Preferred: 1-based shape [..][..] with row j.
        return DFNCOF[j][k]
    except Exception:
        pass
    try:
        # Common caller shape for NMPRI=1: single row in index 0.
        return DFNCOF[j - 1][k]
    except Exception:
        pass
    try:
        return DFNCOF[j][k - 1]
    except Exception:
        pass
    try:
        return DFNCOF[j - 1][k - 1]
    except Exception:
        return 0.0


def DFCALC(
    NUOUT, IPATH, NDESV, NMPRI,
    NLINCO, NLINGO, NNLINQ, NNLCON, NNLGOA,
    IADCON, LISIGN, LPRCOV, LCOVIL, LVCOF,
    COFLIN, RHSLIN, DESVAR, DFNCOF, VILCN,
    CONDEV=0.0, DEVFUN=None, DEVVAR=None, GVAL=None,
    *,
    GCALC=None,
    USRLIN_FN=None,
    write_fn=None,
):
    if DEVFUN is None:
        DEVFUN = [0.0] * (NMPRI + 1)
    if DEVVAR is None:
        DEVVAR = [0.0] * (2 * (NLINGO + NNLGOA) + 1)
    if GVAL is None:
        GVAL = [0.0] * (NNLCON + NNLGOA + 1)

    _writer = None
    if write_fn is not None:
        argc = getattr(getattr(write_fn, "__code__", None), "co_argcount", None)
        if argc == 1:
            def _writer(msg):
                write_fn(msg)
        else:
            def _writer(msg):
                write_fn(NUOUT, msg)

    def w(msg):
        if _writer is not None:
            _writer(msg)

    # If required, call GCALC to calculate nonlinear constraints/goals.
    LCALLG = False
    if ((NNLCON + NNLGOA) > 0) and (IPATH == 1):
        LCALLG = True
    if (NNLCON > 0) and (IPATH == 2):
        LCALLG = True
    if (NNLGOA > 0) and (IPATH == 3):
        LCALLG = True

    if LCALLG and (not LCOVIL):
        if GCALC is None:
            raise ValueError("DFCALC requires GCALC callback when nonlinear terms are requested.")
        gret = GCALC(IPATH, NDESV, NNLCON, NNLGOA, NUOUT, DESVAR)
        if gret is not None:
            if len(gret) == (NNLCON + NNLGOA + 1):
                for j in range(1, NNLCON + NNLGOA + 1):
                    GVAL[j] = gret[j]
            else:
                for j in range(1, NNLCON + NNLGOA + 1):
                    GVAL[j] = gret[j - 1]

        # Suppress user-specified nonlinear constraints.
        for J in range(1, NNLCON + 1):
            if IADCON[J] == 0:
                GVAL[J] = 0.0

    # If required, call USRLIN to update linear data.
    if LVCOF and ((NLINCO + NLINGO) > 0) and (USRLIN_FN is not None):
        DUMVAR = [0.0] * (NDESV + 1)
        for j in range(1, NDESV + 1):
            DUMVAR[j] = DESVAR[j]
        # Fortran call shape: USRLIN(MLINCG, NDVUSR, NLCUSR, NLGUSR, NOUT, DUMVAR, COFLIN, RHSLIN)
        USRLIN_FN(NLINCO + NLINGO, NDESV, NLINCO, NLINGO, NUOUT, DUMVAR, COFLIN, RHSLIN)

    # *******************************************************************
    # IPATH = 1 or 2
    # *******************************************************************
    if (IPATH == 1) or (IPATH == 2):
        SUMVIL = 0.0

        # Evaluate violation of linear constraints.
        if NLINCO != 0:
            for J in range(1, NLINCO + 1):
                CNVIOL = 0.0
                ALHS = 0.0
                for K in range(1, NDESV + 1):
                    ALHS += COFLIN[J][K] * DESVAR[K]
                ARHS = RHSLIN[J]

                if (LISIGN[J] == 1) and (ALHS > ARHS):
                    CNVIOL = ALHS - ARHS
                if LISIGN[J] == 2:
                    CNVIOL = abs(ALHS - ARHS)
                if (LISIGN[J] == 3) and (ALHS < ARHS):
                    CNVIOL = ARHS - ALHS

                if RHSLIN[J] != 0.0:
                    EPSCV = VLINCO * abs(RHSLIN[J])
                else:
                    EPSCV = VLINCO

                if CNVIOL <= EPSCV:
                    if LPRCOV and (CNVIOL > 0.0):
                        w(f" Linear    constraint {J:3d} infeasible, Value = {-CNVIOL:10.3g} (acceptable)\n")
                    CNVIOL = 0.0

                if LPRCOV and (CNVIOL != 0.0):
                    w(f" Linear    constraint {J:3d} infeasible, Value = {-CNVIOL:10.3g}\n")

                SUMVIL += CNVIOL

        CONDEV = SUMVIL
        if LCOVIL:
            return CONDEV, DEVFUN, DEVVAR, GVAL

        # Evaluate violation of nonlinear constraints.
        if NNLCON != 0:
            for J in range(1, NNLCON + 1):
                if J > NNLINQ:
                    CNVIOL = abs(GVAL[J])
                else:
                    if GVAL[J] < 0.0:
                        CNVIOL = abs(GVAL[J])
                    else:
                        CNVIOL = 0.0

                if CNVIOL <= abs(VILCN[J]):
                    if LPRCOV and (CNVIOL > 0.0):
                        w(f" Nonlinear constraint {J:3d} infeasible, Value = {-CNVIOL:10.3g} (acceptable)\n")
                    CNVIOL = 0.0

                if LPRCOV and (CNVIOL != 0.0):
                    w(f" Nonlinear constraint {J:3d} infeasible, Value = {-CNVIOL:10.3g}\n")

                SUMVIL += CNVIOL

        CONDEV = SUMVIL

    # *******************************************************************
    # IPATH = 1 or 3
    # *******************************************************************
    if (IPATH == 1) or (IPATH == 3):
        _devcal_1based(
            NDESV, NLINCO, NLINGO, NNLCON, NNLGOA,
            DESVAR, COFLIN, RHSLIN, GVAL, DEVVAR
        )
        for J in range(1, NMPRI + 1):
            DEVFUN[J] = 0.0
            for K in range(1, 2 * (NLINGO + NNLGOA) + 1):
                DEVFUN[J] += _dfncof_val(DFNCOF, J, K) * DEVVAR[K]

    return CONDEV, DEVFUN, DEVVAR, GVAL

