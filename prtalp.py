"""
C+
C***********************************************************************
C
C Subroutine PRTALP
C
C Purpose: Formatted ALP progress/final-result reporting utilities.
C
C***********************************************************************
C-
"""
from __future__ import annotations


def _w(unit, msg):
    if hasattr(unit, "write"):
        unit.write(msg)
    else:
        print(msg, end="")


def _b1(v, n):
    return 1 if len(v) >= n + 1 else 0


def _b2(m, nr, nc):
    rb = 1 if len(m) >= nr + 1 else 0
    cb = 1 if len(m[rb]) >= nc + 1 else 0
    return rb, cb


def PRDESV(nuout, inumsy, iddesv, desvar, ndesv):
    """Converted from: SUBROUTINE PRDESV (NUOUT, INUMSY, IDDESV, DESVAR, NDESV)"""
    nb = _b1(iddesv, ndesv)
    db = _b1(desvar, ndesv)
    _w(nuout, f"\nDESIGN VARIABLES FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    for i in range(1, ndesv + 1):
        _w(nuout, f"{i:4d} {iddesv[i if nb else i - 1]:>6} = {desvar[i if db else i - 1]:12.6g}\n")
    return

def PRDEVV(nuout, inumsy, nlingo, nnlgoa, devvar, idligo, idnlgo, iddevr):
    """Converted from: SUBROUTINE PRDEVV (NUOUT, INUMSY, NLINGO, NNLGOA, DEVVAR, IDLIGO, IDNLGO, IDDEVR)"""
    vb = _b1(devvar, 2 * (nlingo + nnlgoa))
    gb = _b1(idligo, nlingo)
    nb = _b1(idnlgo, nnlgoa)
    db = _b1(iddevr, 2 * (nlingo + nnlgoa))
    _w(nuout, f"\nDEVIATION VARIABLES FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    for i in range(1, nlingo + 1):
        k = 2 * i - 1
        j = k + 1
        _w(nuout, f"{idligo[i if gb else i-1]:>6}  {k:4d} {iddevr[k if db else k-1]:>6}={devvar[k if vb else k-1]:12.6g}  {j:4d} {iddevr[j if db else j-1]:>6}={devvar[j if vb else j-1]:12.6g}\n")
    for i in range(1, nnlgoa + 1):
        idx = nlingo + i
        k = 2 * idx - 1
        j = k + 1
        _w(nuout, f"{idnlgo[i if nb else i-1]:>6}  {k:4d} {iddevr[k if db else k-1]:>6}={devvar[k if vb else k-1]:12.6g}  {j:4d} {iddevr[j if db else j-1]:>6}={devvar[j if vb else j-1]:12.6g}\n")
    return

def PRDFUN(nuout, inumsy, nmpri, ndevar, condev, devfun):
    """Converted from: SUBROUTINE PRDFUN (NUOUT, INUMSY, NMPRI, NDEVAR, CONDEV, DEVFUN)"""
    fb = _b1(devfun, nmpri)
    _w(nuout, f"\nDEVIATION FUNCTION VALUE FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    if condev != 0:
        _w(nuout, f"Constraint Violation Value = {condev:12.6g}\n")
    for i in range(1, nmpri + 1):
        _w(nuout, f"Priority Level {i:3d} = {devfun[i if fb else i - 1]:12.6g}\n")
    return

def PRBNDS(nuout, inumsy, ndesv, vbouns, desvar, iddesv):
    """Converted from: SUBROUTINE PRBNDS (NUOUT, INUMSY, NDESV, VBOUNS, DESVAR, IDDESV)"""
    nb = _b1(iddesv, ndesv)
    db = _b1(desvar, ndesv)
    vr = 1 if len(vbouns) >= 3 else 0
    vc = 1 if len(vbouns[vr]) >= ndesv + 1 else 0
    _w(nuout, f"\nBOUNDS ON DESIGN VARIABLES FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    for i in range(1, ndesv + 1):
        lo = vbouns[1 if vr else 0][i if vc else i - 1]
        hi = vbouns[2 if vr else 1][i if vc else i - 1]
        dv = desvar[i if db else i - 1]
        active = " " if (abs(lo - dv) > 1.0e-12 and abs(hi - dv) > 1.0e-12) else "*"
        _w(nuout, f"{i:3d} {iddesv[i if nb else i-1]:>6} {active} {lo:12.6g} <= {dv:12.6g} <= {hi:12.6g}\n")
    return

def PRLINC(nuout, inumsy, ndesv, nlinco, nlingo, coflin, lisign, rhslin, iddesv, idlico, idligo, iddevr):
    """Converted from: SUBROUTINE PRLINC (NUOUT, INUMSY, NDESV, NLINCO, NLINGO, COFLIN, LISIGN, RHSLIN, IDDESV, IDLICO, IDLIGO, IDDEVR)"""
    cr, cc = _b2(coflin, nlinco + nlingo, ndesv)
    sb = _b1(lisign, nlinco + nlingo)
    rb = _b1(rhslin, nlinco + nlingo)
    nb = _b1(iddesv, ndesv)
    cb = _b1(idlico, nlinco)
    gb = _b1(idligo, nlingo)
    sign = {1: "<=", 2: "=", 3: ">="}
    _w(nuout, f"\nLINEAR CONSTRAINTS AND GOALS FOR SYNTHESIS CYCLE NUMBER: {inumsy}\n")
    for i in range(1, nlinco + 1):
        lhs = []
        for j in range(1, ndesv + 1):
            a = coflin[i if cr else i - 1][j if cc else j - 1]
            if a != 0.0:
                lhs.append(f"({a:.6g}*{iddesv[j if nb else j-1]})")
        _w(nuout, f"{i:3d} {idlico[i if cb else i-1]:>6}: {' + '.join(lhs)} {sign.get(lisign[i if sb else i-1], '=')} {rhslin[i if rb else i-1]:.6g}\n")
    for i in range(1, nlingo + 1):
        row = nlinco + i
        lhs = []
        for j in range(1, ndesv + 1):
            a = coflin[row if cr else row - 1][j if cc else j - 1]
            if a != 0.0:
                lhs.append(f"({a:.6g}*{iddesv[j if nb else j-1]})")
        _w(nuout, f"{row:3d} {idligo[i if gb else i-1]:>6}: {' + '.join(lhs)} = {rhslin[row if rb else row-1]:.6g}\n")
    return

def PRNLNC(nuout, inumsy, iadcon, modif, ndesv, nnltot, naccum, nnlinq, nnlequ, nlingo, nnlgoa, naccon, gval, dg, dgacc, desvar, rhs, rhsacc, iddesv, idnlco, idnlgo, iddevr):
    """Converted from: SUBROUTINE PRNLNC (NUOUT, INUMSY, IADCON, MODIF, NDESV, NNLTOT, NACCUM, NNLINQ, NNLEQU, NLINGO, NNLGOA, NACCON, GVAL, DG, DGACC, DESVAR, RHS, RHSACC, IDDESV, IDNLCO, IDNLGO, IDDEVR)"""
    _w(nuout, f"\nNONLINEAR CONSTRAINT/GOAL SUMMARY FOR CYCLE {inumsy}\n")
    gb = _b1(gval, nnltot)
    rb = _b1(rhs, nnltot)
    cb = _b1(idnlco, nnlinq + nnlequ)
    nb = _b1(idnlgo, nnlgoa)
    for i in range(1, nnlinq + nnlequ + 1):
        _w(nuout, f"NL-CON {idnlco[i if cb else i-1]:>6}: g={gval[i if gb else i-1]:12.6g} rhs={rhs[i if rb else i-1]:12.6g}\n")
    for i in range(1, nnlgoa + 1):
        idx = nnlinq + nnlequ + i
        _w(nuout, f"NL-GOA {idnlgo[i if nb else i-1]:>6}: g={gval[idx if gb else idx-1]:12.6g} rhs={rhs[idx if rb else idx-1]:12.6g}\n")
    return

def PRLINA(nuout, inumsy, ndesv, nlinco, nlingo, lisign, desvar, coflin, devvar, rhslin, idlico, idligo):
    """Converted from: SUBROUTINE PRLINA (NUOUT, INUMSY, NDESV, NLINCO, NLINGO, LISIGN, DESVAR, COFLIN, DEVVAR, RHSLIN, IDLICO, IDLIGO)"""
    _w(nuout, f"\nLINEAR ACTIVITY INFO FOR CYCLE {inumsy}\n")
    db = _b1(desvar, ndesv)
    cr, cc = _b2(coflin, nlinco + nlingo, ndesv)
    rb = _b1(rhslin, nlinco + nlingo)
    sb = _b1(lisign, nlinco + nlingo)
    cb = _b1(idlico, nlinco)
    gb = _b1(idligo, nlingo)
    for i in range(1, nlinco + nlingo + 1):
        lhs = 0.0
        for j in range(1, ndesv + 1):
            lhs += coflin[i if cr else i - 1][j if cc else j - 1] * desvar[j if db else j - 1]
        name = idlico[i if cb else i - 1] if i <= nlinco else idligo[i - nlinco if gb else i - nlinco - 1]
        _w(nuout, f"{name:>6}: LHS={lhs:12.6g} RHS={rhslin[i if rb else i - 1]:12.6g} SIGN={lisign[i if sb else i - 1]}\n")
    return

def PRNLNA(nuout, inumsy, ndesv, nnlinq, nnlequ, nnltot, naccum, nlingo, modcon, modgdx, newcon, newdg, naccon, iadcon, dg, dgnew, dgacc, rhs, desvar, devvar, rhsnew, rhsacc, idnlco, idnlgo):
    """Converted from: SUBROUTINE PRNLNA (NUOUT, INUMSY, NDESV, NNLINQ, NNLEQU, NNLTOT, NACCUM, NLINGO, MODCON, MODGDX, NEWCON, NEWDG, NACCON, IADCON, DG, DGNEW, DGACC, RHS, DESVAR, DEVVAR, RHSNEW, RHSACC, IDNLCO, IDNLGO)"""
    _w(nuout, f"\nNONLINEAR ACTIVITY INFO FOR CYCLE {inumsy}\n")
    rb = _b1(rhs, nnltot)
    cb = _b1(idnlco, nnlinq + nnlequ)
    gb = _b1(idnlgo, nnltot - (nnlinq + nnlequ))
    for i in range(1, nnlinq + nnlequ + 1):
        _w(nuout, f"CON {idnlco[i if cb else i-1]:>6} RHS={rhs[i if rb else i-1]:12.6g}\n")
    for i in range(nnlinq + nnlequ + 1, nnltot + 1):
        _w(nuout, f"GOA {idnlgo[i-(nnlinq+nnlequ) if gb else i-(nnlinq+nnlequ)-1]:>6} RHS={rhs[i if rb else i-1]:12.6g}\n")
    return

def PRADPC(nuout, inumsy, ndesv, nmodcn, nnucon, modcon, modgdx, newcon, newdg, gval, dg, dgnew, rhsnew, rhs, desvar, iddesv, idnlco):
    """Converted from: SUBROUTINE PRADPC (NUOUT, INUMSY, NDESV, NMODCN, NNUCON, MODCON, MODGDX, NEWCON, NEWDG, GVAL, DG, DGNEW, RHSNEW, RHS, DESVAR, IDDESV, IDNLCO)"""
    mb = _b1(modcon, nmodcn)
    nb = _b1(newcon, nnucon)
    cb = _b1(idnlco, max(nmodcn, nnucon, 1))
    _w(nuout, f"\nADAPTED CONSTRAINT INFORMATION FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    _w(nuout, f"Number of modified constraints     : {nmodcn}\n")
    _w(nuout, f"Number of new constraints          : {nnucon}\n")
    if nmodcn > 0:
        _w(nuout, "* Modified Constraints *\n")
        for i in range(1, nmodcn + 1):
            c = modcon[i if mb else i - 1]
            _w(nuout, f"  {c:4d} {idnlco[c if cb else c-1] if c > 0 else '':>6}\n")
    if nnucon > 0:
        _w(nuout, "* New Constraints *\n")
        for i in range(1, nnucon + 1):
            c = newcon[i if nb else i - 1]
            _w(nuout, f"  {c:4d} {idnlco[c if cb else c-1] if c > 0 else '':>6}\n")
    return

def PRFACT(nuout, inumsy, ndesv, nlinco, nlingo, nnlcon, nnlgoa, iadcon, coflin, desvar, gval, rhslin, lvcof, idlico, idligo, idnlco, idnlgo):
    """Converted from: SUBROUTINE PRFACT (NUOUT, INUMSY, NDESV, NLINCO, NLINGO, NNLCON, NNLGOA, IADCON, COFLIN, DESVAR, GVAL, RHSLIN, LVCOF, IDLICO, IDLIGO, IDNLCO, IDNLGO)"""
    _w(nuout, f"\nSUMMARY OF ACTIVE CONSTRAINTS FOR SYNTHESIS CYCLE NUMBER : {inumsy}\n")
    db = _b1(desvar, ndesv)
    cr, cc = _b2(coflin, nlinco + nlingo, ndesv)
    rb = _b1(rhslin, nlinco + nlingo)
    ib = _b1(iadcon, nnlcon + nnlgoa)
    gb = _b1(gval, nnlcon + nnlgoa)
    cb = _b1(idlico, nlinco)
    lb = _b1(idligo, nlingo)
    nb = _b1(idnlco, nnlcon)
    ng = _b1(idnlgo, nnlgoa)

    _w(nuout, "\nActive Linear Constraints\n")
    found = 0
    for j in range(1, nlinco + 1):
        lhs = 0.0
        for i in range(1, ndesv + 1):
            lhs += coflin[j if cr else j - 1][i if cc else i - 1] * desvar[i if db else i - 1]
        if abs(lhs - rhslin[j if rb else j - 1]) <= 1.0e-8:
            _w(nuout, f"    {idlico[j if cb else j - 1]}\n")
            found += 1
    if found == 0:
        _w(nuout, "    NONE\n")

    if nlingo > 0:
        _w(nuout, "\nActive Linear Goals\n")
        for j in range(1, nlingo + 1):
            _w(nuout, f"    {idligo[j if lb else j - 1]}\n")

    if nnlcon > 0:
        _w(nuout, "\nActive Nonlinear Constraints\n")
        found = 0
        for j in range(1, nnlcon + 1):
            if abs(gval[j if gb else j - 1]) <= 1.0e-8 and iadcon[j if ib else j - 1] > 0:
                _w(nuout, f"    {idnlco[j if nb else j - 1]}\n")
                found += 1
        if found == 0:
            _w(nuout, "    NONE\n")

    if nnlgoa > 0:
        _w(nuout, "\nActive Nonlinear Goals\n")
        for j in range(1, nnlgoa + 1):
            _w(nuout, f"    {idnlgo[j if ng else j - 1]}\n")
    return


