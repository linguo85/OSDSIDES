"""
C+
C***********************************************************************
C
C Subroutine ALPMOD
C
C Purpose: Synthesis-cycle engine coordinating linearization, LP, and updates.
C
C***********************************************************************
C-
"""
def _fmt_x(x, k=5):
    if x is None:
        return "None"
    n = len(x) - 1
    kk = k if k < n else n
    vals = []
    for i in range(1, kk + 1):
        vals.append(f"{x[i]:.6g}")
    if kk < n:
        return "[" + ", ".join(vals) + ", ...]"
    return "[" + ", ".join(vals) + "]"

FEAS_TOL = 1e-8

from alplim import MDEVV, MLEVEL, MGOLMX, MLINCG, MVARMX, MDESV, MNLNCG, MAXACC
from conlin import CONLIN
from conchk import CONCHK
from concor import CONCOR
from conacc import CONACC
from conver import CONVER
from initab import INITAB
from mlinop import MLINOP
from updtab import UPDTAB

def _copytx(n, dst, src):
    for i in range(1, n + 1):
        dst[i] = src[i]

def _is_better(nmpri, con_a, dev_a, con_b, dev_b, lexsml):
    if con_b is None:
        return True
    a_feas = con_a <= FEAS_TOL
    b_feas = con_b <= FEAS_TOL
    if a_feas and not b_feas:
        return True
    if (not a_feas) and b_feas:
        return False
    if (not a_feas) and (not b_feas):
        return con_a < con_b
    return lexsml(nmpri, dev_a, dev_b)

def _gcalc_from_dfcalc(dfcalc, total_ng):
    def _gcalc(IPATH, NDESV, NNLCON, NNLGOA, NUOUT, DESVAR):
        condev, devfun, devvar, gval = dfcalc(DESVAR)
        if len(gval) == total_ng + 1:
            return gval
        out = [0.0] * (total_ng + 1)
        for i in range(1, total_ng + 1):
            out[i] = gval[i - 1]
        return out
    return _gcalc


def _build_vbouns(data):
    ndesv = data.ndesv
    vbouns = [[0.0] * (ndesv + 1) for _ in range(3)]
    for j in range(1, ndesv + 1):
        v = data.variables[j - 1]
        vbouns[1][j] = v.xmin
        vbouns[2][j] = v.xmax
    return vbouns


def _build_pestep(data):
    ndesv = data.ndesv
    p = [0.0] * (ndesv + 1)
    for j in range(1, ndesv + 1):
        v = data.variables[j - 1]
        span = abs(v.xmax - v.xmin)
        # Keep a conservative finite-difference step per variable.
        p[j] = max(1.0e-6, span * 1.0e-4)
    return p


def _avg_convexity_row(d2_row, iactvr, nrelv):
    s = 0.0
    n = 0
    for j in range(1, nrelv + 1):
        if iactvr[j] > 0:
            s += d2_row[j]
            n += 1
    if n == 0:
        return 0.0
    return s / float(n)


def _alloc_2d(n1, n2, fill=0.0):
    return [[fill] * (n2 + 1) for _ in range(n1 + 1)]


def _solve_linear_gp_from_data(
    data,
    x_ref,
    dg,
    rhs,
    iadcon,
    *,
    dgacc=None,
    rhsacc=None,
    dgnew=None,
    rhsnew=None,
    newcon=None,
    naccum=0,
    nnucon=0,
    nmpri=None,
):
    """
    Build and solve the linearized GP tableau inline in ALPMOD.
    This keeps the structure close to original ALPMOD -> INITAB -> MLINOP.
    """
    ndesv = data.ndesv
    nrelv = data.nrelv
    ndisv = getattr(data, "ndisv", 0)
    nlinco = getattr(data, "nlinco", 0)
    nlingo = getattr(data, "nlingo", 0)
    nnlgoa = getattr(data, "nnlgoa", 0)
    nnlinq = getattr(data, "nnlinq", 0)
    nnlequ = getattr(data, "nnlequ", 0)
    nmpri = nmpri if nmpri is not None else max(1, getattr(data, "nmpri", 1) or 1)

    ndevar = 2 * (nlingo + nnlgoa)
    iactvr = [0] + [1] * ndesv
    lisign = [0] * (MLINCG + 1)

    coflin = _alloc_2d(MLINCG, MDESV, 0.0)
    rhslin = [0.0] * (MLINCG + 1)

    for i, c in enumerate(getattr(data, "lin_constraints", []), start=1):
        if i > MLINCG:
            break
        lisign[i] = int(getattr(c, "sign_code", 1) or 1)
        rhslin[i] = float(getattr(c, "rhs", 0.0))
        for (kk, a) in c.terms:
            if 1 <= kk <= ndesv:
                coflin[i][kk] = float(a)

    for i, g in enumerate(getattr(data, "lin_goals", []), start=1):
        row = nlinco + i
        if row > MLINCG:
            break
        rhslin[row] = float(getattr(g, "rhs", 0.0))
        for (kk, a) in g.terms:
            if 1 <= kk <= ndesv:
                coflin[row][kk] = float(a)

    dfncof = _alloc_2d(MLEVEL, MDEVV, 0.0)
    user_dfncof = getattr(data, "dfncof_matrix", None)
    if user_dfncof:
        max_i = min(nmpri, len(user_dfncof) - 1)
        for i in range(1, max_i + 1):
            row_len = len(user_dfncof[i]) - 1 if user_dfncof[i] else 0
            max_j = min(ndevar, row_len)
            for j in range(1, max_j + 1):
                dfncof[i][j] = float(user_dfncof[i][j])
    else:
        for j in range(1, ndevar + 1):
            dfncof[1][j] = 1.0

    vbouns = _alloc_2d(2, MDESV, 0.0)
    for j in range(1, ndesv + 1):
        v = data.variables[j - 1]
        vbouns[1][j] = float(v.xmin)
        vbouns[2][j] = float(v.xmax)

    amatx = _alloc_2d(MGOLMX, MVARMX, 0.0)
    blo = [0.0] * (MVARMX + 1)
    bup = [0.0] * (MVARMX + 1)
    brhs = [0.0] * (MGOLMX + 1)
    ctwo = _alloc_2d(MLEVEL, MVARMX, 0.0)

    nfix = 0
    nrfix = 0

    nfix, nrfix, amatx, blo, bup, brhs, ctwo = INITAB(
        ndesv, nrelv, ndisv, ndevar,
        nlinco, nlingo, nmpri, nnlgoa,
        iactvr, lisign, coflin, dfncof, rhslin, vbouns, False,
        nfix, nrfix, amatx, blo, bup, brhs, ctwo,
    )

    if dgacc is None:
        dgacc = _alloc_2d(MAXACC, MDESV, 0.0)
    if rhsacc is None:
        rhsacc = [0.0] * (MAXACC + 1)
    if dgnew is None:
        dgnew = _alloc_2d(MNLNCG, MDESV, 0.0)
    if rhsnew is None:
        rhsnew = [0.0] * (MNLNCG + 1)
    if newcon is None:
        newcon = [0] * (MNLNCG + 1)

    ncol = 0
    nrow = 0
    ncol, nrow, amatx, brhs, ctwo = UPDTAB(
        naccum, ndesv, nlinco, nlingo, nnlequ, nnlgoa, nnlinq, nnucon,
        iactvr, iadcon, newcon,
        coflin, dg, dgacc, dgnew,
        rhs, rhsacc, rhslin, rhsnew,
        False,
        ncol, nrow,
        amatx, brhs, ctwo,
    )

    if nrow <= 0:
        return list(x_ref)

    djmat = _alloc_2d(MLEVEL, MVARMX, 0.0)
    xval = [0.0] * (MVARMX + 1)
    zval = [0.0] * (MLEVEL + 1)

    MLINOP(
        6, ncol, ndesv, nfix, nrfix,
        nmpri, nrow, getattr(data, "nvsel", 0),
        amatx, blo, bup, brhs, ctwo,
        djmat, xval, zval,
    )

    x2 = [0.0] * (ndesv + 1)
    jcol = 0
    for j in range(1, ndesv + 1):
        if iactvr[j] > 0:
            jcol += 1
            x2[j] = xval[jcol]
        else:
            x2[j] = x_ref[j]
    return x2


def ALPMOD_RUN(
    data,
    *,
    dfcalc,
    adremo,
    lexsml,
    copytx=None,
    write_fn=None,
    max_cycles=50,
    NADREM=20,
    DELREM=5e-4,
    LADAP=True,
    LADREM=True,
    stop_tol=5e-4,
    min_cycles=5,
    print_vars=5,
    patience=3,
    x_start=None,
    nmpri=None,
):
    if copytx is None:
        copytx = _copytx

    def w(s):
        if write_fn is not None:
            write_fn(s)

    ndesv = data.ndesv
    nnlcon = getattr(data, "nnlcon", 0)
    nnlgoa = getattr(data, "nnlgoa", 0)
    nnlinq = getattr(data, "nnlinq", nnlcon)
    nrelv = getattr(data, "nrelv", ndesv)
    nvsel = getattr(data, "nvsel", 0)
    total_ng = nnlcon + nnlgoa
    if nmpri is None:
        nmpri = getattr(data, "nmpri", 1) or 1

    # -------------------------
    # Initialize X1
    # -------------------------
    x1 = [0.0] * (ndesv + 1)
    if x_start is not None:
        copytx(ndesv, x1, x_start)
    else:
        for j in range(1, ndesv + 1):
            x1[j] = data.variables[j - 1].xguess

    con1, dev1, _, _ = dfcalc(x1)
    dev1 = list(dev1)

    bestX = [0.0] * (ndesv + 1)
    copytx(ndesv, bestX, x1)
    bestCon = con1
    bestDev = list(dev1)
    best_iter = 0
    completed_cycles = 0

    # stop_tol/min_cycles/patience are retained in the signature for
    # compatibility with existing callers.

    fracx = [0.0] * (ndesv + 1)
    for j in range(1, ndesv + 1):
        fracx[j] = 1.0e-4
    fracz = [0.0] * (nmpri + 2)
    for j in range(1, nmpri + 2):
        fracz[j] = 1.0e-4

    iactvr = [0] + [1] * ndesv
    vbouns = _build_vbouns(data)
    pestep = _build_pestep(data)
    gcalc = _gcalc_from_dfcalc(dfcalc, total_ng)

    # Fortran-style accumulated nonlinear constraints across synthesis cycles.
    naccum = 0
    naccit = [0] * (MAXACC + 1)
    naccon = [0] * (MAXACC + 1)
    dgacc = _alloc_2d(MAXACC, MDESV, 0.0)
    rhsacc = [0.0] * (MAXACC + 1)

    w("\n")
    w("============================================================\n")
    w("OUTPUT FROM MODULE ALPMOD (Python translation)\n")
    w("============================================================\n\n")

    for k in range(1, max_cycles + 1):
        completed_cycles = k
        x1_prev = [0.0] * (ndesv + 1)
        copytx(ndesv, x1_prev, x1)
        con1_prev = con1
        dev1_prev = list(dev1)

        w(f"[ALPMOD] cycle {k}/{max_cycles}\n")
        w(f"  X1 CONDEV={con1}  DEVFUN[1]={dev1[1] if len(dev1)>1 else dev1[0]}\n")
        w(f"  X1 vars: {_fmt_x(x1, print_vars)}\n")

        if total_ng > 0:
            # Build local nonlinear values at X1.
            _, _, _, gval0 = dfcalc(x1)
            if len(gval0) == total_ng + 1:
                gval = list(gval0)
            else:
                gval = [0.0] * (total_ng + 1)
                for i in range(1, total_ng + 1):
                    gval[i] = gval0[i - 1]

            iadcon = [0] * (total_ng + 1)
            modif = [0] * (total_ng + 1)
            for nc in range(1, nnlcon + 1):
                iadcon[nc] = nc

            dg = [[0.0] * (ndesv + 1) for _ in range(total_ng + 1)]
            dgtngt = [[0.0] * (ndesv + 1) for _ in range(total_ng + 1)]
            d2gdx2 = [[0.0] * (ndesv + 1) for _ in range(total_ng + 1)]

            dg, dgtngt, d2gdx2 = CONLIN(
                6, ndesv, nnlcon, nnlgoa, nvsel,
                iactvr, iadcon,
                x1, vbouns, pestep, gval,
                dg, dgtngt, d2gdx2,
                gcalc,
                write_fn=None,
            )

            rhs = [0.0] * (total_ng + 1)
            for nc in range(1, total_ng + 1):
                s = 0.0
                for j in range(1, ndesv + 1):
                    s += dg[nc][j] * x1[j]
                rhs[nc] = s - gval[nc]

            for nc in range(1, nnlcon + 1):
                sumrhs = 0.0
                for j in range(1, ndesv + 1):
                    sumrhs += dg[nc][j] * x1[j]
                iadcon[nc], modif = CONCHK(
                    nc, ndesv, nnlcon, iactvr,
                    dg, gval, sumrhs, vbouns,
                    iadcon[nc], modif
                )

            convex = [0.0] * (total_ng + 1)
            for nc in range(1, total_ng + 1):
                convex[nc] = _avg_convexity_row(d2gdx2[nc], iactvr, nrelv)

        if total_ng <= 0:
            iadcon = [0]
            dg = [[0.0] * (ndesv + 1)]
            rhs = [0.0]
            convex = [0.0]

        # Per-cycle adapted-constraint buffers (filled by CONCOR when LADAP=True).
        nnucon_cycle = 0
        newcon_cycle = [0] * (max(1, total_ng) + 1)
        dgnew_cycle = [[0.0] * (ndesv + 1) for _ in range(max(1, total_ng) + 1)]
        rhsnew_cycle = [0.0] * (max(1, total_ng) + 1)

        # Fortran-equivalent path: obtain X2 from linearized LP only.
        bestX2 = _solve_linear_gp_from_data(
            data,
            x1,
            dg,
            rhs,
            iadcon,
            dgacc=dgacc,
            rhsacc=rhsacc,
            naccum=naccum,
            nmpri=nmpri,
        )
        bestCon2, bestDev2, _, _ = dfcalc(bestX2)
        bestDev2 = list(bestDev2)

        w(f"  X2(proposed) CONDEV={bestCon2}  DEVFUN[1]={bestDev2[1] if len(bestDev2)>1 else bestDev2[0]}\n")
        w(f"  X2 vars: {_fmt_x(bestX2, print_vars)}\n")

        if total_ng > 0 and LADAP:
            nmodcn = 0
            nnucon = 0
            modcon = [0] * (total_ng + 1)
            modgdx = [[0] * (ndesv + 1) for _ in range(total_ng + 1)]
            modseq = [0] * (total_ng + 1)
            newcon = [0] * (total_ng + 1)
            newdg = [[0] * (ndesv + 1) for _ in range(total_ng + 1)]
            newseq = [0] * (total_ng + 1)
            dgnew = [[0.0] * (ndesv + 1) for _ in range(total_ng + 1)]
            rhsnew = [0.0] * (total_ng + 1)

            cc = CONCOR(
                ndesv, nnlinq, nrelv, iactvr, iadcon,
                convex, x1, bestX2, dg, dgtngt, d2gdx2,
                rhs,
                nmodcn, nnucon,
                modcon, modgdx, modseq,
                newcon, newdg, newseq,
                dgnew, rhsnew,
            )
            w(f"  LIN: admissible={sum(1 for i in range(1, nnlcon + 1) if iadcon[i] > 0)}"
              f"  modified={cc['NMODCN']}  new={cc['NNUCON']}\n")
            nnucon_cycle = cc["NNUCON"]
            newcon_cycle = cc["NEWCON"]
            dgnew_cycle = cc["DGNEW"]
            rhsnew_cycle = cc["RHSNEW"]

            # Follow original ALPMOD flow: if CONCOR generated adapted
            # constraints, rebuild tableau and resolve LP for updated X2.
            if (cc["NMODCN"] > 0) or (cc["NNUCON"] > 0):
                bestX2 = _solve_linear_gp_from_data(
                    data,
                    x1,
                    dg,
                    cc["RHS"],
                    iadcon,
                    dgacc=dgacc,
                    rhsacc=rhsacc,
                    naccum=naccum,
                    dgnew=cc["DGNEW"],
                    rhsnew=cc["RHSNEW"],
                    newcon=cc["NEWCON"],
                    nnucon=cc["NNUCON"],
                    nmpri=nmpri,
                )
                bestCon2, bestDev2, _, _ = dfcalc(bestX2)
                bestDev2 = list(bestDev2)

        if LADREM:
            x_new, dev_new, con_new, rbest = adremo(
                CONVX1=con1,
                DESVX1=x1,
                DESVX2=bestX2,
                DFUNX1=dev1,
                NADREM=NADREM,
                DELREM=DELREM
            )

            con_eval, dev_eval, _, _ = dfcalc(x_new)
            dev_eval = list(dev_eval)

            w(f"  ADREMO rbest={rbest}\n")
            w(f"  Xnew CONDEV={con_eval}  DEVFUN[1]={dev_eval[1] if len(dev_eval)>1 else dev_eval[0]}\n")
            w(f"  Xnew vars: {_fmt_x(x_new, print_vars)}\n")
        else:
            x_new = bestX2
            con_eval = bestCon2
            dev_eval = list(bestDev2)
            w("  ADREMO skipped (LADREM=False)\n")
            w(f"  Xnew CONDEV={con_eval}  DEVFUN[1]={dev_eval[1] if len(dev_eval)>1 else dev_eval[0]}\n")
            w(f"  Xnew vars: {_fmt_x(x_new, print_vars)}\n")

        copytx(ndesv, x1, x_new)
        con1 = con_eval
        dev1 = dev_eval

        improved_best = _is_better(nmpri, con1, dev1, bestCon, bestDev, lexsml)

        if improved_best:
            bestCon = con1
            bestDev = list(dev1)
            copytx(ndesv, bestX, x1)
            best_iter = k

        # Convergence check aligned with original ALPMOD intent.
        nz = nmpri + 1
        zstar = [0.0] * (nz + 1)
        z1 = [0.0] * (nz + 1)
        z2 = [0.0] * (nz + 1)
        zstar[1] = bestCon
        z1[1] = con1_prev
        z2[1] = con1
        for j in range(2, nz + 1):
            zstar[j] = bestDev[j - 1] if (j - 1) < len(bestDev) else 0.0
            z1[j] = dev1_prev[j - 1] if (j - 1) < len(dev1_prev) else 0.0
            z2[j] = dev1[j - 1] if (j - 1) < len(dev1) else 0.0

        _, lconsv, lcondf, _ = CONVER(
            ndesv, nz, k, 0,
            bestX, x1_prev, x1,
            zstar, z1, z2,
            fracx, fracz
        )
        if lconsv and lcondf and k >= max(1, min_cycles):
            w("[ALPMOD] stop: CONVER satisfied (LCONSV and LCONDF true)\n")
            break

        # Fortran behavior: after a non-converged cycle, accumulate constraints
        # only if the current point is feasible.
        if total_ng > 0 and con1 == 0.0:
            naccum, naccit, naccon, dgacc, rhsacc = CONACC(
                k, naccum, ndesv, nnlinq, nnucon_cycle,
                iadcon, naccit, naccon, newcon_cycle,
                convex, dg, dgnew_cycle, rhs, rhsnew_cycle,
                LADAP,
                dgacc, rhsacc,
            )

    w("\n")
    w("[ALPMOD] best found:\n")
    w(f"  BEST_CYCLE={best_iter}\n")
    w(f"  CONDEV={bestCon}  DEVFUN[1]={bestDev[1] if len(bestDev)>1 else bestDev[0]}\n")
    w("------------------------------------------------------------\n")

    return bestX, bestCon, bestDev, best_iter, completed_cycles


ALPMOD = ALPMOD_RUN



