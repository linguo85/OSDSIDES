"""
C+
C***********************************************************************
C
C Program CODP
C
C Purpose: Decoupling point of a supply chain (ported from press.dat/f).
C
C***********************************************************************
C-
"""
from __future__ import annotations

import math

from alpdat import ALPData, VariableDef, LinearExpr


def get_alpdata() -> ALPData:
    d = ALPData()

    d.ptitles = [
        "Problem Title",
        "    Decoupling point of a SC                                                 ",
    ]

    d.nrelv = 6
    d.ndisv = 0
    d.nvsel = 6
    d.nvint = 0
    d.ndesv = 12
    d.lvdisc = False

    d.variables = [
        VariableDef(1, "Mrls", "R", 7000.0, 9999.0, 8600.0),
        VariableDef(2, "Mrlsm", "R", 7000.0, 9999.0, 9900.0),
        VariableDef(3, "Mrlm", "R", 7000.0, 9999.0, 7500.0),
        VariableDef(4, "Mrlmr", "R", 7000.0, 9999.0, 9990.0),
        VariableDef(5, "Mrlr", "R", 7000.0, 9999.0, 8650.0),
        VariableDef(6, "Mrlrc", "R", 7000.0, 9999.0, 7790.0),
        VariableDef(7, "SRM", "B", 0.0, 0.0, 0.0),
        VariableDef(8, "SFG", "B", 0.0, 0.0, 0.0),
        VariableDef(9, "MRM", "B", 0.0, 0.0, 0.0),
        VariableDef(10, "MFG", "B", 0.0, 0.0, 0.0),
        VariableDef(11, "RRM", "B", 0.0, 0.0, 0.0),
        VariableDef(12, "RFG", "B", 1.0, 1.0, 1.0),
    ]

    d.nlinco = 1
    d.nnlinq = 2
    d.nnlequ = 0
    d.nlingo = 0
    d.nnlgoa = 3
    d.nnltot = d.nnlinq + d.nnlgoa
    d.nnlcon = d.nnlinq
    d.ndevar = d.nnltot

    d.lin_constraints = [
        LinearExpr(
            name="DPPT",
            nterms=6,
            terms_raw=["(7,1)", "(8,1)", "(9,1)", "(10,1)", "(11,1)", "(12,1)"],
            terms=[(7, 1.0), (8, 1.0), (9, 1.0), (10, 1.0), (11, 1.0), (12, 1.0)],
            sign_raw="==",
            sign_code=2,
            rhs=1.0,
        ),
    ]
    d.lin_goals = []

    d.blocks_raw = {
        "DEVFUN": [
            "   1    : level",
            "   1 3  : level 1, 3 terms",
            "  (-1,0.3) (-2,0.3) (3,0.4)",
        ],
        "STOPCR": [
            "1  0  10  0.1  0.1",
        ],
        "NLINCO": [
            "slbtml  1 : service level bottom line",
            "promin  2 : profit min",
        ],
        "NLINGO": [
            "profit  1 : max profit",
            "sevlev  2 : max service level",
            "varian  3 : min variance of reliabilities",
        ],
        "ALPOUT": [
            "     1   1   1   1   1   1   1   1  1  1",
        ],
        "USRMOD": [
            "    1   0   0   0",
        ],
        "OPTIMP": [
            "    -0.05   0.5  0.2",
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
    mrls = DESVAR[0]
    mrlsm = DESVAR[1]
    mrlm = DESVAR[2]
    mrlmr = DESVAR[3]
    mrlr = DESVAR[4]
    mrlrc = DESVAR[5]
    srm = DESVAR[6]
    sfg = DESVAR[7]
    mrm = DESVAR[8]
    mfg = DESVAR[9]
    rrm = DESVAR[10]
    rfg = DESVAR[11]

    rls = 0.99 + mrls * 0.000001
    rlsm = 0.99 + mrlsm * 0.000001
    rlm = 0.99 + mrlm * 0.000001
    rlmr = 0.99 + mrlmr * 0.000001
    rlr = 0.99 + mrlr * 0.000001
    rlrc = 0.99 + mrlrc * 0.000001

    pmin = 11.0
    pmax = 12.0
    pave = 0.5 * (pmin + pmax)
    ptmin = 9000.0
    slmin = 0.957
    slave = 0.9986
    ts, tsm, tm, tmr, tr, trc = 1.0, 0.5, 1.0, 0.5, 1.0, 0.5
    one, zero = 1.0, 0.0
    nine = 9.0

    hcsrm, scsrm = 0.3, 0.4
    hcsfg, scsfg = 0.3, 0.45
    hcmrm, scmrm = 0.35, 0.5
    hcmfg, scmfg = 0.4, 0.55
    hcrrm, scrrm = 0.45, 0.6
    hcrfg, scrfg = 0.5, 0.65

    pcs, pcm, pcr = 1.5, 1.7, 1.8
    tcsm, tcmr, tcrc = 0.8, 0.9, 1.0

    dpusrm = srm
    dpusfg = srm + sfg
    dpumrm = srm + sfg + mrm
    dpumfg = srm + sfg + mrm + mfg
    dpurrm = srm + sfg + mrm + mfg + rrm
    dpurfg = srm + sfg + mrm + mfg + rrm + rfg

    dpdsrm = srm + sfg + mrm + mfg + rrm + rfg
    dpdsfg = sfg + mrm + mfg + rrm + rfg
    dpdmrm = srm + mfg + rrm + rfg
    dpdmfg = mfg + rrm + rfg
    dpdrrm = rrm + rfg
    dpdrfg = rfg

    srmt = dpusrm * ts
    sfgt = dpusfg * tsm
    mrmt = dpumrm * tm
    mfgt = dpumfg * tmr
    rrmt = dpurrm * tr
    rfgt = dpurfg * trc
    t = srmt + sfgt + mrmt + mfgt + rrmt + rfgt

    tave = 3.2
    a = 1000.0
    rlt = math.exp((tave + a) / (t + a) - 1.004005) ** 0.3

    sl = rls * rlsm * rlm * rlmr * rlr * rlrc * rlt
    p = max(pave * math.exp(sl - slave) * ((sl - slmin) / (slave - slmin)), nine)
    d = 500.0 + 6400.0 * sl - 640.0 * (p - pmin)

    rfgf = (6200.0 * (pave / p)) / ((rlt * rlrc) ** pave)
    rrmf = (6200.0 * (pave / p)) / ((rlt * rlrc * rlr) ** pave)
    mfgf = (6200.0 * (pave / p)) / ((rlt * rlrc * rlr * rlmr) ** pave)
    mrmf = (6200.0 * (pave / p)) / ((rlt * rlrc * rlr * rlmr * rlm) ** pave)
    sfgf = (6200.0 * (pave / p)) / ((rlt * rlrc * rlr * rlmr * rlm * rlsm) ** pave)
    srmf = (6200.0 * (pave / p)) / (sl ** pave)

    rfgd = d * math.exp(1.0 - rlt * rlrc)
    rrmd = d * math.exp(1.0 - rlt * rlrc * rlr)
    mfgd = d * math.exp(1.0 - rlt * rlrc * rlr * rlmr)
    mrmd = d * math.exp(1.0 - rlt * rlrc * rlr * rlmr * rlm)
    sfgd = d * math.exp(1.0 - rlt * rlrc * rlr * rlmr * rlm * rlsm)
    srmd = d * math.exp(sl)

    thcsrm = max(srmf - srmd, zero) * hcsrm * dpdsrm
    tscsrm = max(srmd - srmf, zero) * scsrm * dpdsrm
    csrm = thcsrm + tscsrm

    thcsfg = max(sfgf - sfgd, zero) * hcsfg * dpdsfg
    tscsfg = max(sfgd - sfgf, zero) * scsfg * dpdsfg
    csfg = thcsfg + tscsfg

    thcmrm = max(mrmf - mrmd, zero) * hcmrm * dpdmrm
    tscmrm = max(mrmd - mrmf, zero) * scmrm * dpdmrm
    cmrm = thcmrm + tscmrm

    thcmfg = max(mfgf - mfgd, zero) * hcmfg * dpdmfg
    tscmfg = max(mfgd - mfgf, zero) * scmfg * dpdmfg
    cmfg = thcmfg + tscmfg

    thcrrm = max(rrmf - rrmd, zero) * hcrrm * dpdrrm
    tscrrm = max(rrmd - rrmf, zero) * scrrm * dpdrrm
    crrm = thcrrm + tscrrm

    thcrfg = max(rfgf - rfgd, zero) * hcrfg * dpdrfg
    tscrfg = max(rfgd - rfgf, zero) * scrfg * dpdrfg
    crfg = thcrfg + tscrfg

    thsc = csrm + csfg + cmrm + cmfg + crrm + crfg

    meanrl = (rls + rlsm + rlm + rlmr + rlr + rlrc) / 6.0
    vrls = abs(rls - meanrl)
    vrlsm = abs(rlsm - meanrl)
    vrlm = abs(rlm - meanrl)
    vrlmr = abs(rlmr - meanrl)
    vrlr = abs(rlr - meanrl)
    vrlrc = abs(rlrc - meanrl)
    v = vrls + vrlsm + vrlm + vrlmr + vrlr + vrlrc

    t1 = 50000.0
    t2 = 1.0

    qrfg = dpdrfg * rfgf + (dpurfg - rfg) * rfgd
    qrrm = dpdrrm * rrmf + (dpurrm - rrm) * rrmd
    qmfg = dpdmfg * mfgf + (dpumfg - mfg) * mfgd
    qmrm = dpdmrm * mrmf + (dpumrm - mrm) * mrmd
    qsfg = dpdsfg * sfgf + (dpusfg - sfg) * sfgd
    qsrm = dpdsrm * srmf + (dpusrm - srm) * srmd

    tpcs1 = max(abs(dpusrm - dpdsrm), zero) * qsrm * pcs
    tpcs2 = max(one - abs(dpusrm - dpdsrm), zero) * qsfg * pcs
    tpcs = tpcs1 + tpcs2

    ttcsm1 = max(abs(dpusfg - dpdsfg), zero) * qsfg * tcsm
    ttcsm2 = max(one - abs(dpusfg - dpdsfg), zero) * qmrm * tcsm
    ttcsm = ttcsm1 + ttcsm2

    tpcm1 = max(abs(dpumrm - dpdmrm), zero) * qmrm * pcm
    tpcm2 = max(one - abs(dpumrm - dpdmrm), zero) * qmfg * pcm
    tpcm = tpcm1 + tpcm2

    ttcmr1 = max(abs(dpumfg - dpdmfg), zero) * qmfg * tcmr
    ttcmr2 = max(one - abs(dpumfg - dpdmfg), zero) * qrrm * tcmr
    ttcmr = ttcmr1 + ttcmr2

    tpcr1 = max(abs(dpurrm - dpdrrm), zero) * qrrm * pcr
    tpcr2 = max(one - abs(dpurrm - dpdrrm), zero) * qrfg * pcr
    tpcr = tpcr1 + tpcr2

    ttcrc1 = max(abs(dpurfg - dpdrfg), zero) * qrfg * tcrc
    ttcrc2 = max(one - abs(dpurfg - dpdrfg), zero) * d * tcrc
    ttcrc = ttcrc1 + ttcrc2

    tpc = tpcs + tpcm + tpcr
    ttc = ttcsm + ttcmr + ttcrc
    ctot = thsc + tpc + ttc
    stot = p * d
    ptot = stot - ctot

    if (IPATH == 1) or (IPATH == 2):
        CONSTR[0] = sl - slmin
        CONSTR[1] = ptot - ptmin

    if (IPATH == 1) or (IPATH == 3):
        GOALS[0] = ptot / t1 - 1.0
        GOALS[1] = ((sl - 0.99) / (t2 - 0.99)) * 3.8 - 1.0
        GOALS[2] = v * 115.0

    return


def USRLIN(MLINCG, NDESV, NLINCO, NLINGO, NOUT, DESVAR, COFLIN, RHSLIN):
    return

