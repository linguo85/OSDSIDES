"""
C+
C***********************************************************************
C
C Subroutine ADREMO
C
C Purpose: Adaptive reduced-move search (linear scan + golden section).
C
C***********************************************************************
C-
"""
def ADNUPT(NDESV, NRELV, X1, X2, XNEW, REMO):
    for j in range(1, NDESV + 1):
        if j <= NRELV:
            XNEW[j] = X1[j] + REMO * (X2[j] - X1[j])
        else:
            XNEW[j] = X2[j]


def ADREMO(
    NUOUT, NDESV, NRELV, NMPRI,
    NNLINQ, NLINCO, NLINGO, NNLCON, NNLGOA,
    IADCON, LISIGN, LVCOF, COFLIN, RHSLIN,
    DFNCOF, VILCN, NADREM, DELREM, CONVX1,
    DESVX1, DESVX2, DFUNX1,
    DFCALC, LEXSML, COPYTX,
    write_fn=None,
):
    GOLD1 = 0.618034
    GOLD2 = 0.381966

    if write_fn is None:
        def _w(msg):
            return
    else:
        argc = getattr(getattr(write_fn, "__code__", None), "co_argcount", 2)
        if argc <= 1:
            def _w(msg):
                write_fn(msg)
        else:
            def _w(msg):
                write_fn(NUOUT, msg)

    def _dfcalc(ipath, x):
        con, dfn, _, _ = DFCALC(
            NUOUT, ipath, NDESV, NMPRI,
            NLINCO, NLINGO, NNLINQ, NNLCON, NNLGOA,
            IADCON, LISIGN, False, False, LVCOF,
            COFLIN, RHSLIN, x, DFNCOF, VILCN,
        )
        return con, list(dfn)

    IPATH = 1
    SMLMOV = DELREM
    RMAXFS = 1.0
    _w(" ADREMO: ADAPTIVE REDUCED MOVE INFORMATION\n"
       " =========================================\n\n")

    DESVS = [0.0] * (NDESV + 1)
    DESVA = [0.0] * (NDESV + 1)
    DESVB = [0.0] * (NDESV + 1)
    DESVN = [0.0] * (NDESV + 1)

    CONVX2, DFUNX2 = _dfcalc(IPATH, DESVX2)
    NCALLS = 1
    if CONVX1 > 0.0:
        _w(" I ** Initial point (X1) is infeasible\n")
    if CONVX2 > 0.0:
        _w(" I ** New point (X2) is infeasible\n")

    if (CONVX1 > 0.0) and (CONVX2 == 0.0):
        _w("    Using best reduced move = 1\n")
        return DESVX2, DFUNX2, CONVX2, 1.0

    if (CONVX1 > 0.0) and (CONVX2 > 0.0):
        CONSML = CONVX2
        COPYTX(NDESV, DESVS, DESVX2)

        dremo = 2.0 / float(max(1, NADREM))
        nsteps = max(1, int(round(1.0 / dremo)))
        for k in range(1, nsteps + 1):
            remo = k * dremo
            if remo > 1.0:
                remo = 1.0
            ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVN, remo)
            condev, _ = _dfcalc(IPATH, DESVN)
            NCALLS += 1
            if condev < CONSML:
                CONSML = condev
                COPYTX(NDESV, DESVS, DESVN)

        COPYTX(NDESV, DESVX2, DESVS)
        _w(" I ** Least infeasible point being returned\n\n")
        return DESVX2, DFUNX2, CONSML, 0.0

    if (CONVX1 == 0.0) and (CONVX2 > 0.0):
        for _ in range(1, max(1, NADREM // 2) + 1):
            RMAXFS *= 0.75
            ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVN, RMAXFS)
            COPYTX(NDESV, DESVX2, DESVN)
            CONVX2, DFUNX2 = _dfcalc(IPATH, DESVX2)
            NCALLS += 1
            if (CONVX1 == 0.0) and (CONVX2 == 0.0):
                _w(f" I ** Maximum reduced move for feasibility = {RMAXFS:12.5g}\n")
                break

    if (CONVX1 == 0.0) and (CONVX2 == 0.0):
        pass

    if RMAXFS < SMLMOV:
        return DESVX2, DFUNX2, CONVX2, 0.0

    IPATH = 3

    if LEXSML(NMPRI, DFUNX2, DFUNX1):
        RBEST = 1.0
        COPYTX(NDESV, DESVS, DESVX2)
        DEVFNS = list(DFUNX2)
        CONBEST = CONVX2
        _w(" I ** New point (X2) from linearized solution is BETTER than initial point (X1)\n")
    else:
        RBEST = 0.0
        COPYTX(NDESV, DESVS, DESVX1)
        DEVFNS = list(DFUNX1)
        CONBEST = CONVX1
        _w(" I ** New point (X2) from linearized solution is WORSE than initial point (X1)\n")

    dremo = 0.2
    RBEST = RMAXFS
    nsteps = max(1, int(round(RMAXFS / dremo)))
    for k in range(1, nsteps + 1):
        remo = k * dremo
        if remo > RMAXFS:
            remo = RMAXFS
        ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVN, remo)
        condev, devfnn = _dfcalc(IPATH, DESVN)
        NCALLS += 1
        if LEXSML(NMPRI, devfnn, DEVFNS):
            RBEST = remo
            COPYTX(NDESV, DESVS, DESVN)
            DEVFNS = list(devfnn)
            CONBEST = condev

    RMAX = min(RMAXFS, RBEST + dremo)
    RMIN = RBEST - dremo
    if RMIN > RMAXFS:
        RMIN = RMAXFS - dremo
    if RMIN < 0.0:
        RMIN = 0.0
    _w(f" I ** Best reduced move lies between {RMIN:10.3g} and {RMAX:10.3g}\n")

    # Fortran uses IF (NADREM .LT. (KMAX+3)) GO TO 800.
    # Here KMAX is treated as calls spent before golden section.
    KMAX = NCALLS
    if (NADREM >= (KMAX + 3)) and (RMAX - RMIN > DELREM):
        REMA = RMIN + (RMAX - RMIN) * GOLD2
        ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVA, REMA)
        CONA, DEVFNA = _dfcalc(IPATH, DESVA)
        NCALLS += 1

        REMB = RMIN + (RMAX - RMIN) * GOLD1
        ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVB, REMB)
        CONB, DEVFNB = _dfcalc(IPATH, DESVB)
        NCALLS += 1

        while (NCALLS < max(1, NADREM)) and (abs(REMB - REMA) > DELREM):
            if LEXSML(NMPRI, DEVFNB, DEVFNA):
                RMIN = REMA
                REMA = REMB
                DEVFNA = list(DEVFNB)
                CONA = CONB
                REMB = RMIN + (RMAX - RMIN) * GOLD1
                ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVB, REMB)
                CONB, DEVFNB = _dfcalc(IPATH, DESVB)
            else:
                RMAX = REMB
                REMB = REMA
                DEVFNB = list(DEVFNA)
                CONB = CONA
                REMA = RMIN + (RMAX - RMIN) * GOLD2
                ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVA, REMA)
                CONA, DEVFNA = _dfcalc(IPATH, DESVA)
            NCALLS += 1

        if LEXSML(NMPRI, DEVFNA, DEVFNB):
            REMB = REMA
            COPYTX(NDESV, DESVB, DESVA)
            DEVFNB = list(DEVFNA)
            CONB = CONA
        _w(f" I ** Golden section: Best reduced move = {REMB:10.4g}\n")

        if LEXSML(NMPRI, DEVFNB, DEVFNS):
            RBEST = REMB
            COPYTX(NDESV, DESVS, DESVB)
            DEVFNS = list(DEVFNB)
            CONBEST = CONB

    if RBEST <= SMLMOV:
        REMS = DELREM
        _w(f" W ** Best reduced move ({RBEST:10.4g}) is smaller than {SMLMOV:10.4g}\n"
           f" Reduced move reset to DELREM = {REMS:10.4g}\n")
        ADNUPT(NDESV, NRELV, DESVX1, DESVX2, DESVS, REMS)
        CONBEST, DEVFNS = _dfcalc(IPATH, DESVS)
        RBEST = REMS
    else:
        _w(f"\n I ** Best reduced move = {RBEST:10.4g}\n\n")

    COPYTX(NDESV, DESVX2, DESVS)
    DFUNX2 = [0.0] * (NMPRI + 1)
    COPYTX(NMPRI, DFUNX2, DEVFNS)
    return DESVX2, DFUNX2, CONBEST, RBEST

