"""
C+
C***********************************************************************
C
C Subroutine DEVCAL
C
C Purpose: Compute deviation-variable values from constraints/goals.
C
C***********************************************************************
C-
"""
def DEVCAL(NDESV, NLINCO, NLINGO, NNLCON, NNLGOA, DESVAR, COFLIN, RHSLIN, GVAL, DEVVAR):
    if NLINGO > 0:
        IRV = 0
        #         DO 105 NC = NLINCO + 1, NLINCO + NLINGO
        for NC in range(NLINCO, NLINCO + NLINGO):
            GSUM = -RHSLIN[NC]
            #            DO 100 I = 1, NDESV
            for I in range(0, NDESV):
                GSUM = GSUM + COFLIN[NC][I] * DESVAR[I]
            #  100       CONTINUE
            #C
            #C           Set deviation variables.
            #C
            if GSUM < 0.0:
                DEVVAR[IRV] = -GSUM
                DEVVAR[IRV + 1] = 0.0
            else:
                DEVVAR[IRV] = 0.0
                DEVVAR[IRV + 1] = GSUM
            #C
            #C           Increment deviation variable counter.
            #C
            IRV = IRV + 2
        #  105    CONTINUE
    #C
    #C
    #C     Calculate deviation variable values for nonlinear goals.
    #C
    if NNLGOA > 0:
        IRV = 2 * NLINGO
        #         NC = NNLCON
        #         DO 110 I = 1, NNLGOA
        for I in range(0, NNLGOA):
            NC = NNLCON + I
            if GVAL[NC] < 0.0:
                DEVVAR[IRV] = -GVAL[NC]
                DEVVAR[IRV + 1] = 0.0
            else:
                DEVVAR[IRV] = 0.0
                DEVVAR[IRV + 1] = GVAL[NC]
            #C
            #C           Increment deviation variable counter.
            #C
            IRV = IRV + 2
        #  110    CONTINUE
    #C
    #C
    #C     End calculation of deviation variables for nonlinear goals.
    #C
    return
    #C
    #C***********************************************************************
    #C     End of Subroutine DEVCAL
    #C***********************************************************************
    #C
    #      END

