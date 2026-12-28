"""
C+
C***********************************************************************
C
C Subroutine COEFF2
C
C Purpose: Second-order corrected coefficient for nonlinear linearization.
C
C***********************************************************************
C-
"""
import math

def COEFF2(GZERO, DGZERO, DG2, TINY):
    if abs(DGZERO) >= TINY:
        DISC = DGZERO * DGZERO - 2.0 * GZERO * DG2
        if DISC >= 0.0:
            ROOT = math.sqrt(DISC)
            DX1 = -DGZERO + ROOT
            DX2 = -DGZERO - ROOT

            if (DX1 != 0.0) and (DX2 != 0.0):
                if abs(DX1) <= abs(DX2):
                    DGRET = -GZERO * DG2 / DX1
                else:
                    DGRET = -GZERO * DG2 / DX2
            else:
                DGRET = DGZERO
        else:
            DGRET = DGZERO
    else:
        DGRET = DGZERO

    return DGRET





