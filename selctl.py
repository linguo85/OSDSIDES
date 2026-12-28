"""
C+
C***********************************************************************
C
C Program SELCTL
C
C Purpose: Selection-process controller and high-level orchestration.
C
C***********************************************************************
C-
"""
from __future__ import annotations

from selmer import SELMER

def SELCTL_MAIN():
    """Converted from: PROGRAM SELCTL"""
    nselpr = 1
    lprsel = True
    lsense = True
    nuout = None
    idfile = "selinp.json"
    ncpatt = 0
    numatt = [0]
    ratnew = []
    ialtrk = [0] * 16
    amerit = [0.0] * 16

    SELMER(
        nselpr,
        lprsel,
        lsense,
        nuout,
        idfile,
        ncpatt,
        numatt,
        ratnew,
        ialtrk,
        amerit,
    )
    return ialtrk, amerit


if __name__ == "__main__":
    SELCTL_MAIN()


