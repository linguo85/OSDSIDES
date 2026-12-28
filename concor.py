"""
C+
C***********************************************************************
C
C Subroutine CONCOR
C
C Purpose: Adapt nonlinear constraint linearizations for next LP solve.
C
C***********************************************************************
C-
"""


def CONCOR(
    NDESV, NNLINQ, NRELV, IACTVR, IADCON,
    CONVEX, DESVX1, DESVX2, DG, DGTNGT, D2GDX2,
    RHS,
    NMODCN, NNUCON,
    MODCON, MODGDX, MODSEQ,
    NEWCON, NEWDG, NEWSEQ,
    DGNEW, RHSNEW,
    tiny=1.0e-12,
):
    """
    Python translation of Fortran CONCOR with 1-based indexing.

    Returns a dict so callers can read updated counters/arrays directly.
    DG and RHS are updated in place for modified (non-convex) constraints.
    """
    ICON = 0
    NNUCON = 0
    NMODCN = 0

    # For every nonlinear inequality constraint:
    for NC in range(1, NNLINQ + 1):
        if IADCON[NC] > 0:
            ICON += 1
            RHSNEW[NC] = RHS[NC]
            NERR = 0

            # For all design variables:
            for IRV in range(1, NDESV + 1):
                if (IRV <= NRELV) and (IACTVR[IRV] > 0):
                    deltax = DESVX2[IRV] - DESVX1[IRV]
                    deltag = DG[NC][IRV] * deltax
                    dltagq = DGTNGT[NC][IRV] * deltax + 0.5 * D2GDX2[NC][IRV] * (deltax ** 2)
                    erdltg = deltag - dltagq

                    if (erdltg > 0.0) and (abs(deltax) > tiny):
                        NERR += 1
                        DGNEW[NC][IRV] = dltagq / deltax
                        RHSNEW[NC] = RHSNEW[NC] + (DGNEW[NC][IRV] - DG[NC][IRV]) * DESVX1[IRV]

                        # Convex constraint: mark as candidate new-constraint coefficient.
                        if CONVEX[NC] <= -0.15:
                            NEWDG[NC][IRV] = 1
                            MODGDX[NC][IRV] = 0
                        else:
                            # Non-convex constraint: overwrite current linearization.
                            MODGDX[NC][IRV] = 1
                            NEWDG[NC][IRV] = 0
                            DG[NC][IRV] = DGNEW[NC][IRV]
                    else:
                        DGNEW[NC][IRV] = DG[NC][IRV]
                        NEWDG[NC][IRV] = 0
                        MODGDX[NC][IRV] = 0
                else:
                    DGNEW[NC][IRV] = DG[NC][IRV]
                    NEWDG[NC][IRV] = 0
                    MODGDX[NC][IRV] = 0

            # If corrections were detected, classify as new (convex) or modified (non-convex).
            if NERR > 0:
                if CONVEX[NC] <= -0.15:
                    NNUCON += 1
                    NEWCON[NNUCON] = NC
                    NEWSEQ[NNUCON] = ICON
                else:
                    NMODCN += 1
                    RHS[NC] = RHSNEW[NC]
                    MODCON[NMODCN] = NC
                    MODSEQ[NMODCN] = ICON

    return {
        "NMODCN": NMODCN,
        "NNUCON": NNUCON,
        "MODCON": MODCON,
        "MODGDX": MODGDX,
        "MODSEQ": MODSEQ,
        "NEWCON": NEWCON,
        "NEWDG": NEWDG,
        "NEWSEQ": NEWSEQ,
        "DG": DG,
        "DGNEW": DGNEW,
        "RHS": RHS,
        "RHSNEW": RHSNEW,
    }
