"""
C+
C***********************************************************************
C
C Program EXPCTL
C
C Purpose: Exploration/experiment control entry for DSIDES workflows.
C
C***********************************************************************
C-
"""
from pathlib import Path
from alputl import EXPTAB, MKNAME


def _next_data_line(lines, idx):
    n = len(lines)
    while idx < n:
        line = lines[idx].rstrip("\n")
        idx += 1
        if line.strip() == "":
            continue
        return line, idx
    raise ValueError("Unexpected EOF while reading EXPCTL input.")


def _read_ints(lines, idx, n):
    line, idx = _next_data_line(lines, idx)
    parts = line.split()
    if len(parts) < n:
        raise ValueError(f"Expected {n} ints, got line: {line!r}")
    vals = [int(parts[i]) for i in range(n)]
    return vals, idx


def _read_name_bound(lines, idx):
    line, idx = _next_data_line(lines, idx)
    p = line.split()
    if len(p) < 3:
        raise ValueError(f"Expected name + 2 bounds, got: {line!r}")
    return p[0][:6].ljust(6), float(p[1]), float(p[2]), idx


def _read_name(lines, idx):
    line, idx = _next_data_line(lines, idx)
    p = line.split()
    if len(p) < 1:
        raise ValueError(f"Expected name, got: {line!r}")
    return p[0][:6].ljust(6), idx


def EXPCTL(
    ppc_path="ALPPPC.DAT",
    ppi_path="ALPPPI.DAT",
    output_path="ALPEXP.DAT",
    *,
    exptab_fn=EXPTAB,
    mkname_fn=MKNAME,
):
    ppc_path = Path(ppc_path)
    ppi_path = Path(ppi_path)
    output_path = Path(output_path)

    # ------------------------------------------------------------------
    # Read and store the control data
    # ------------------------------------------------------------------
    ppc_lines = ppc_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0

    # Read over the problem title
    _, i = _next_data_line(ppc_lines, i)
    _, i = _next_data_line(ppc_lines, i)

    (NDESV, NDEVAR), i = _read_ints(ppc_lines, i, 2)
    (NNLINQ, NNLEQU, NNLGOA), i = _read_ints(ppc_lines, i, 3)
    NNLTOT = NNLINQ + NNLEQU + NNLGOA
    (NMPRI,), i = _read_ints(ppc_lines, i, 1)
    (NTITER,), i = _read_ints(ppc_lines, i, 1)

    IDDESV = [""] * (NDESV + 1)
    VBOUNS = [[0.0] * (NDESV + 1) for _ in range(3)]
    for k in range(1, NDESV + 1):
        nm, lo, hi, i = _read_name_bound(ppc_lines, i)
        IDDESV[k] = nm
        VBOUNS[1][k] = lo
        VBOUNS[2][k] = hi

    IDDEVR = [""] * (NDEVAR + 1)
    for k in range(1, NDEVAR + 1):
        nm, i = _read_name(ppc_lines, i)
        IDDEVR[k] = nm

    IDNLCO = [""] * (NNLINQ + NNLEQU + 1)
    for k in range(1, NNLINQ + NNLEQU + 1):
        nm, i = _read_name(ppc_lines, i)
        IDNLCO[k] = nm

    IDNLGO = [""] * (NNLGOA + 1)
    for k in range(1, NNLGOA + 1):
        nm, i = _read_name(ppc_lines, i)
        IDNLGO[k] = nm

    # ------------------------------------------------------------------
    # Read and store iteration based information data
    # ------------------------------------------------------------------
    ppi_lines = ppi_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    j = 0

    PTITLE = ["", "", ""]
    PTITLE[1], j = _next_data_line(ppi_lines, j)
    PTITLE[2], j = _next_data_line(ppi_lines, j)

    DESVAR = [[0.0] * (NTITER + 2) for _ in range(NDESV + 1)]
    DEVVAR = [[0.0] * (NTITER + 2) for _ in range(NDEVAR + 1)]
    CONDEV = [0.0] * (NTITER + 2)
    DEVFUN = [[0.0] * (NTITER + 2) for _ in range(NMPRI + 1)]
    GVAL = [[0.0] * (NTITER + 2) for _ in range(max(1, NNLTOT) + 1)]

    RHS = [[0.0] * (NTITER + 1) for _ in range(max(1, NNLTOT) + 1)]
    DG = [[[0.0] * (NTITER + 1) for _ in range(NDESV + 1)] for _ in range(max(1, NNLTOT) + 1)]
    DGTNGT = [[[0.0] * (NTITER + 1) for _ in range(NDESV + 1)] for _ in range(max(1, NNLTOT) + 1)]
    D2GDX2 = [[[0.0] * (NTITER + 1) for _ in range(NDESV + 1)] for _ in range(max(1, NNLTOT) + 1)]

    def _read_float():
        nonlocal j
        ln, j2 = _next_data_line(ppi_lines, j)
        j = j2
        return float(ln.split()[0])

    for _ in range(1, NTITER + 1):
        _, j = _next_data_line(ppi_lines, j)   # separator
        iter_line, j = _next_data_line(ppi_lines, j)
        ITER = int(iter_line.split()[0])
        _, j = _next_data_line(ppi_lines, j)   # separator

        for r in range(1, NDESV + 1):
            DESVAR[r][ITER] = _read_float()
        for r in range(1, NDEVAR + 1):
            DEVVAR[r][ITER] = _read_float()
        _, j = _next_data_line(ppi_lines, j)   # separator

        CONDEV[ITER] = _read_float()
        for r in range(1, NMPRI + 1):
            DEVFUN[r][ITER] = _read_float()

        if NNLTOT > 0:
            for nc in range(1, NNLTOT + 1):
                GVAL[nc][ITER] = _read_float()
                RHS[nc][ITER] = _read_float()
                for c in range(1, NDESV + 1):
                    DG[nc][c][ITER] = _read_float()
                for c in range(1, NDESV + 1):
                    D2GDX2[nc][c][ITER] = _read_float()
                for c in range(1, NDESV + 1):
                    DGTNGT[nc][c][ITER] = _read_float()

    # Final solution
    _, j = _next_data_line(ppi_lines, j)
    iter_line, j = _next_data_line(ppi_lines, j)
    _ = int(iter_line.split()[0])
    _, j = _next_data_line(ppi_lines, j)

    for r in range(1, NDESV + 1):
        DESVAR[r][NTITER + 1] = _read_float()
    for r in range(1, NDEVAR + 1):
        DEVVAR[r][NTITER + 1] = _read_float()
    _, j = _next_data_line(ppi_lines, j)
    CONDEV[NTITER + 1] = _read_float()
    for r in range(1, NMPRI + 1):
        DEVFUN[r][NTITER + 1] = _read_float()
    if NNLTOT > 0:
        for nc in range(1, NNLTOT + 1):
            GVAL[nc][NTITER + 1] = _read_float()

    # ------------------------------------------------------------------
    # Write export file
    # ------------------------------------------------------------------
    with output_path.open("w", encoding="utf-8") as f:
        def _wf(_unit, msg):
            f.write(msg)

        f.write(f"{PTITLE[1]}\n")
        f.write(f"{PTITLE[2]}\n")
        f.write("\n")
        f.write(f"{NDESV} = Number of design variables\n")
        f.write(f"{NDEVAR} = Number of deviation variables\n")
        f.write(f"{NNLINQ} = Number of nonlinear inequality constraints\n")
        f.write(f"{NNLEQU} = Number of nonlinear equality constraints\n")
        f.write(f"{NNLGOA} = Number of nonlinear goals\n")
        f.write(f"{NMPRI} = Number of goal priority levels\n")
        f.write(f"{NTITER} = Number of iterations performed\n\n")

        title = "* TRACE OF DESIGN VARIABLES    (last value = FINAL SOLUTION)"
        exptab_fn(12, NDESV, NDESV, NTITER + 1, NTITER + 1, DESVAR, title, IDDESV, write_fn=_wf)

        title = "* TRACE OF DEVIATION VARIABLES (last value = FINAL SOLUTION)"
        exptab_fn(12, NDEVAR, NDEVAR, NTITER + 1, NTITER + 1, DEVVAR, title, IDDEVR, write_fn=_wf)

        IDDUM = [""] * (NMPRI + 2)
        DUMVAR = [[0.0] * (NTITER + 2) for _ in range(NMPRI + 2)]
        IDDUM[1] = "CONVIL"
        for i1 in range(2, NMPRI + 2):
            IDDUM[i1] = mkname_fn("PLEV", i1 - 1)
        for jj in range(1, NTITER + 2):
            DUMVAR[1][jj] = CONDEV[jj]
            for i1 in range(2, NMPRI + 2):
                DUMVAR[i1][jj] = DEVFUN[i1 - 1][jj]
        title = "* TRACE OF OBJECTIVE FUNCTION  (last value = FINAL SOLUTION)"
        exptab_fn(12, NMPRI + 1, NMPRI + 1, NTITER + 1, NTITER + 1, DUMVAR, title, IDDUM, write_fn=_wf)

    return {
        "NDESV": NDESV,
        "NDEVAR": NDEVAR,
        "NNLTOT": NNLTOT,
        "NMPRI": NMPRI,
        "NTITER": NTITER,
        "output_path": str(output_path),
    }



