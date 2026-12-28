"""
C+
C***********************************************************************
C
C Subroutine ALPDAT
C
C Purpose: Read ALP input blocks and build in-memory problem data.
C
C***********************************************************************
C-
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import TextIO, Optional, List, Dict, Tuple
import re
from alputl import mkname as _utl_mkname, iqsign as _utl_iqsign, splitc as _utl_splitc

@dataclass
class VariableDef:
    #C     Read design variable information
    number: int
    name: str
    vtype: str
    xmin: float
    xmax: float
    xguess: float


@dataclass
class LinearExpr:
    #C     One linear constraint/goal expression as terms + rhs/sign
    name: str
    nterms: int
    terms_raw: List[str] = field(default_factory=list)
    terms: List[Tuple[int, float]] = field(default_factory=list)  # (var_index_1based, coefficient)
    sign_raw: str = ""
    sign_code: int = 0
    rhs: float = 0.0


@dataclass
class ALPData:
    ptitles: List[str] = field(default_factory=lambda: ["", ""])

    # NUMSYS
    nrelv: int = 0
    ndisv: int = 0
    nvsel: int = 0
    nvint: int = 0
    ndesv: int = 0
    lvdisc: bool = False

    # SYSVAR
    variables: List[VariableDef] = field(default_factory=list)

    # NUMCAG
    nlinco: int = 0
    nnlinq: int = 0
    nnlequ: int = 0
    nlingo: int = 0
    nnlgoa: int = 0
    nnltot: int = 0
    nnlcon: int = 0
    ndevar: int = 0

    # LINCON / LINGOL
    lin_constraints: List[LinearExpr] = field(default_factory=list)
    lin_goals: List[LinearExpr] = field(default_factory=list)

    # other blocks raw
    blocks_raw: Dict[str, List[str]] = field(default_factory=dict)


def _is_blank_or_comment(line: str) -> bool:
    s = line.strip()
    if not s:
        return True
    if s.startswith(("C", "c", "*", "!")):
        return True
    return False


def _get_block_name(line: str) -> Optional[str]:
    s = line.strip()
    if not s:
        return None
    token = s.split()[0].upper()
    if not token:
        return None
    return token[:6]


def _mkname(prefix: str, k: int) -> str:
    return _utl_mkname(prefix, k).strip()


def _iqsign(sign: str) -> int:
    jj, _ = _utl_iqsign(sign)
    if jj > 0:
        return jj
    s = sign.strip().upper()
    if s in ("=<", "L"):
        return 1
    if s in ("=", "E"):
        return 2
    if s in ("=>", "G"):
        return 3
    return 0


def _splitc(term: str) -> Tuple[int, float]:
    # Fortran SPLITC(CIR(K), NDUM, VAL)
    # supports:
    #   "(1,2.0)" "( -1,0.3 )"
    #   "2.5*X3"  "-1*X2"  "X1"
    #   "2.5*3" (fallback)
    t = term.strip()
    t = t.strip("()") if t.count("(") == 0 else t

    if not t.strip():
        return 0, 0.0

    # pattern: (index,coef)  e.g. "(1,2.0)" or "(-1,0.3)"
    m = re.match(r"^\s*\(\s*([+-]?\d+)\s*,\s*([+-]?\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?)\s*\)\s*$", term)
    if m:
        idx, coef = _utl_splitc(complex(float(m.group(1)), float(m.group(2))))
        return idx, coef

    t2 = term.strip().strip("()").strip()

    m = re.match(r"^\s*([+-]?\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?)\s*\*\s*X(\d+)\s*$", t2, re.I)
    if m:
        coef = float(m.group(1))
        idx = int(m.group(2))
        return idx, coef

    m = re.match(r"^\s*X(\d+)\s*$", t2, re.I)
    if m:
        return int(m.group(1)), 1.0

    m = re.match(r"^\s*([+-]?\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?)\s*\*\s*(\d+)\s*$", t2, re.I)
    if m:
        coef = float(m.group(1))
        idx = int(m.group(2))
        return idx, coef

    return 0, 0.0


def _read_next_nonblank(f: TextIO) -> Optional[str]:
    while True:
        pos = f.tell()
        line = f.readline()
        if not line:
            return None
        if _is_blank_or_comment(line):
            continue
        return line.rstrip("\n")


def _read_raw_until_next_block(f: TextIO) -> List[str]:
    known = {
        "PTITLE", "NUMSYS", "SYSVAR", "NUMCAG", "LINCON", "LINGOL",
        "ENDPRB", "XPLORE", "ALPOUT", "STOPCR", "ADPCTL", "ADREMO",
        "FIXVAR", "USRDAT", "USERAN", "USRMOD", "OPTIMP", "SUPCON",
        "PVALFX", "PVALFZ", "PVDISC", "PVCVIL", "PVREMO", "PVSTEP",
        "INITFS", "NLINCO", "NLINGO", "DEVFUN"
    }
    raw: List[str] = []
    while True:
        pos = f.tell()
        line = f.readline()
        if not line:
            break
        s = line.rstrip("\n")
        if _is_blank_or_comment(s):
            raw.append(s)
            continue
        blk = _get_block_name(s)
        if blk and blk in known:
            f.seek(pos)
            break
        raw.append(s)
    return raw


def read_alpdat(path: str) -> ALPData:
    data = ALPData()

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        while True:
            line = _read_next_nonblank(f)
            if line is None:
                break

            blknam = _get_block_name(line)
            if not blknam:
                continue

            if blknam == "ENDPRB":
                data.blocks_raw.setdefault(blknam, []).append(line)
                tail = _read_raw_until_next_block(f)
                data.blocks_raw[blknam].extend(tail)
                break

            if blknam == "PTITLE":
                t1 = f.readline()
                t2 = f.readline()
                data.ptitles = [
                    (t1.rstrip("\n") if t1 else ""),
                    (t2.rstrip("\n") if t2 else ""),
                ]
                continue

            if blknam == "NUMSYS":
                nums = _read_next_nonblank(f)
                if nums is None:
                    raise ValueError("NUMSYS block ended unexpectedly")
                parts = nums.split()
                if len(parts) < 3:
                    raise ValueError(f"NUMSYS expects 3 ints, got: {nums}")
                data.nvint = 0
                data.nrelv = int(parts[0])
                data.ndisv = int(parts[1])
                data.nvsel = int(parts[2])
                if data.ndisv > 0:
                    data.lvdisc = True
                data.ndesv = data.nrelv + data.ndisv + data.nvsel
                continue

            if blknam == "SYSVAR":
                if data.ndesv <= 0:
                    raise ValueError("SYSVAR seen before NUMSYS or NDESV not set")
                data.variables = []
                for k in range(1, data.ndesv + 1):
                    row = _read_next_nonblank(f)
                    if row is None:
                        raise ValueError("SYSVAR ended unexpectedly")
                    toks = row.split()

                    name = ""
                    if toks and not re.fullmatch(r"[+-]?\d+", toks[0]):
                        name = toks[0]
                        toks = toks[1:]
                    if len(toks) < 4:
                        raise ValueError(f"SYSVAR expects J XMIN XMAX XGES, got: {row}")

                    j = int(toks[0])
                    xmin = float(toks[1])
                    xmax = float(toks[2])
                    xges = float(toks[3])

                    if not name:
                        name = _mkname("X", k)

                    if j <= data.nrelv:
                        vtype = "R"
                    elif j > (data.nrelv + data.ndisv):
                        vtype = "B"
                    else:
                        vtype = "D"

                    if (xges < xmin) or (xges > xmax):
                        xges = 0.5 * (xmin + xmax)

                    data.variables.append(VariableDef(j, name, vtype, xmin, xmax, xges))
                continue

            if blknam == "NUMCAG":
                nums = _read_next_nonblank(f)
                if nums is None:
                    raise ValueError("NUMCAG block ended unexpectedly")
                parts = nums.split()
                if len(parts) < 5:
                    raise ValueError(f"NUMCAG expects 5 ints, got: {nums}")
                data.nlinco = int(parts[0])
                data.nnlinq = int(parts[1])
                data.nnlequ = int(parts[2])
                data.nlingo = int(parts[3])
                data.nnlgoa = int(parts[4])

                data.ndevar = (data.nlingo + data.nnlgoa) * 2
                data.nnltot = data.nnlinq + data.nnlequ + data.nnlgoa
                data.nnlcon = data.nnlinq + data.nnlequ
                continue

            if blknam == "LINCON":
                if data.nlinco <= 0:
                    data.blocks_raw[blknam] = _read_raw_until_next_block(f)
                    continue

                data.lin_constraints = []
                for j in range(1, data.nlinco + 1):
                    header = _read_next_nonblank(f)
                    if header is None:
                        raise ValueError("LINCON ended unexpectedly (header)")

                    toks = header.split()
                    name = ""
                    if toks and not re.fullmatch(r"[+-]?\d+", toks[0]):
                        name = toks[0]
                        toks = toks[1:]
                    if not name:
                        name = _mkname("LICO", j)

                    if len(toks) < 1:
                        raise ValueError(f"LINCON header expects NTERMS, got: {header}")
                    nterms = int(toks[0])

                    terms_line = _read_next_nonblank(f)
                    if terms_line is None:
                        raise ValueError("LINCON ended unexpectedly (terms)")
                    terms_raw = terms_line.split()
                    while len(terms_raw) < nterms:
                        extra = _read_next_nonblank(f)
                        if extra is None:
                            break
                        terms_raw.extend(extra.split())
                    terms_raw = terms_raw[:nterms]

                    parsed_terms: List[Tuple[int, float]] = []
                    for t in terms_raw:
                        idx, coef = _splitc(t)
                        parsed_terms.append((idx, coef))

                    sr = _read_next_nonblank(f)
                    if sr is None:
                        raise ValueError("LINCON ended unexpectedly (sign/rhs)")
                    sr_toks = sr.split()
                    sign_raw = sr_toks[0] if sr_toks else ""
                    rhs = float(sr_toks[1]) if len(sr_toks) > 1 else 0.0
                    sign_code = _iqsign(sign_raw)

                    data.lin_constraints.append(
                        LinearExpr(
                            name=name,
                            nterms=nterms,
                            terms_raw=terms_raw,
                            terms=parsed_terms,
                            sign_raw=sign_raw,
                            sign_code=sign_code,
                            rhs=rhs,
                        )
                    )
                continue

            if blknam == "LINGOL":
                if data.nlingo <= 0:
                    data.blocks_raw[blknam] = _read_raw_until_next_block(f)
                    continue

                data.lin_goals = []
                for _ in range(1, data.nlingo + 1):
                    header = _read_next_nonblank(f)
                    if header is None:
                        raise ValueError("LINGOL ended unexpectedly (header)")

                    toks = header.split()
                    name = ""
                    if toks and not re.fullmatch(r"[+-]?\d+", toks[0]):
                        name = toks[0]
                        toks = toks[1:]

                    if len(toks) < 2:
                        raise ValueError(f"LINGOL header expects K NTERMS, got: {header}")
                    k = int(toks[0])
                    nterms = int(toks[1])

                    if not name:
                        name = _mkname("LIGO", k)

                    terms_line = _read_next_nonblank(f)
                    if terms_line is None:
                        raise ValueError("LINGOL ended unexpectedly (terms)")
                    terms_raw = terms_line.split()
                    while len(terms_raw) < nterms:
                        extra = _read_next_nonblank(f)
                        if extra is None:
                            break
                        terms_raw.extend(extra.split())
                    terms_raw = terms_raw[:nterms]

                    parsed_terms: List[Tuple[int, float]] = []
                    for t in terms_raw:
                        idx, coef = _splitc(t)
                        parsed_terms.append((idx, coef))

                    sr = _read_next_nonblank(f)
                    if sr is None:
                        raise ValueError("LINGOL ended unexpectedly (rhs)")
                    sr_toks = sr.split()
                    rhs = float(sr_toks[0]) if sr_toks else 0.0

                    data.lin_goals.append(
                        LinearExpr(
                            name=name,
                            nterms=nterms,
                            terms_raw=terms_raw,
                            terms=parsed_terms,
                            sign_raw="",
                            sign_code=0,
                            rhs=rhs,
                        )
                    )
                continue

            data.blocks_raw[blknam] = [line]
            data.blocks_raw[blknam].extend(_read_raw_until_next_block(f))

    return data

def ALPDAT(path: str) -> ALPData:
    """Fortran-style entry point alias."""
    return read_alpdat(path)

