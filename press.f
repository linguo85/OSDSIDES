C
C
      SUBROUTINE USRINP (NDESV, NINP, NOUT, DESVAR)
C
C***  DUMMY ROUTINE.  Not used.
C
      INTEGER NDESV, NINP, NOUT
      REAL DESVAR(NDESV)
C
      RETURN
      END



      SUBROUTINE USROUT (NDESV, NOUT, DESVAR, LCONDF, LCONSV, LXFEAS)
C
C***  DUMMY ROUTINE.  Not used in the formulation
C
      INTEGER NDESV, NOUT
      REAL DESVAR(NDESV)
      LOGICAL LCONDF, LCONSV, LXFEAS
C
      RETURN
      END



      SUBROUTINE USRANA (NDESV, NOUT, DESVAR)
C
C***  DUMMY ROUTINE.  Not used in the formulation
C
      INTEGER NDESV, NOUT
      REAL DESVAR(NDESV)
C
      RETURN
      END



      SUBROUTINE USRMON (NDESV, NDEVAR, NMPRI, NNLCON, NNLGOA, NOUT,
     &                   DESVAR, DEVVAR, CONDEV, DEVFUN, GVAL)
C
C***  DUMMY ROUTINE.  Not used in the formulation
C
      INTEGER NOUT, NDESV, NDEVAR, NMPRI, NNLCON, NNLGOA
      REAL DESVAR(NDESV), DEVVAR(NDEVAR),
     &     CONDEV, DEVFUN(NMPRI), GVAL(NNLCON+NNLGOA)
C
      RETURN
      END



C+
C***********************************************************************
C
C Subroutine USRSET
C
C Purpose:  Evaluate non-linear constraints and goals.
C           NOTE - Do not specify the deviation variables 
C
C-----------------------------------------------------------------------
C Arguments       Name     Type   Description
C ---------       ----     ----   -----------
C Input:          IPATH    int    = 1   Evaluate constraints and goals
C                                 = 2   Evaluate constraints only
C                                 = 3   Evaluate goals only
C                 NDESV    int    Number of design variables
C                 MNLNCG   int    Max. number of nonlinear constraints
C                                 and goals
C                 NOUT     int    Output file/device number
C                 DESVAR   real   Vector of current system variables
C
C Output:         CONSTR   real   Vector of constraint values  
C                 GOALS    real   Vector of goal values
C
C Input/Output:   none
C-----------------------------------------------------------------------
C Common Blocks:  none
C
C Include Files:  none
C
C Calls to:       none
C-----------------------------------------------------------------------
C Development History
C
C Modifications:
C
C***********************************************************************
C-
C
      SUBROUTINE USRSET (IPATH, NDESV, MNLNCG, NOUT, DESVAR,
     &                   CONSTR, GOALS)
C
C---------------------------------------
C     Arguments:
C---------------------------------------
C
      INTEGER IPATH, NDESV, MNLNCG, NOUT
C
      REAL DESVAR(NDESV)
      REAL CONSTR(MNLNCG), GOALS(MNLNCG)
C
C---------------------------------------
C     Local variables:
C---------------------------------------
C
      REAL rls, rlsm, rlm, rlmr, rlr, rlrc, SRM, SFG, MRM, MFG, RRM, RFG
      REAL Mrls, Mrlsm, Mrlm, Mrlmr, Mrlr, Mrlrc, ts, tsm, tm, tmr, tr 
      REAL trc, rlt
      REAL DPUSRM, DPUSFG, DPUMRM, DPUMFG, DPURRM, DPURFG
      REAL SRMT, SFGT, MRMT, MFGT, RRMT, RFGT, T, Tave, a, b, zero, one
      REAL sl, slmin, slave, p, pmin, pmax, pave, D, PTmin, nine 
      REAL RFGF, RRMF, MFGF, MRMF, SFGF, SRMF
      REAL RFGD, RRMD, MFGD, MRMD, SFGD, SRMD
      REAL hcsrm, scsrm, hcsfg, scsfg, hcmrm, scmrm
      REAL hcmfg, scmfg, hcrrm, scrrm, hcrfg, scrfg
      REAL THCSRM, TSCSRM, THCSFG, TSCSFG, THCMRM, TSCMRM
      REAL THCMFG, TSCMFG, THCRRM, TSCRRM, THCRFG, TSCRFG
      REAL pcs, pcm, pcr, tcsm, tcmr, tcrc
      REAL TPCS, TPCM, TPCR, TTCSM, TTCMR, TTCRC
      REAL TPCS1, TPCS2, TPCM1, TPCM2, TPCR1, TPCR2
      REAL TTCSM1, TTCSM2, TTCMR1, TTCMR2, TTCRC1, TTCRC2
      REAL QSRM, QSFG, QMRM, QMFG, QRRM, QRFG, THSC, TPC, TTC
      REAL DPDSRM, DPDSFG, DPDMRM, DPDMFG, DPDRRM, DPDRFG
      REAL CSRM, CSFG, CMRM, CMFG, CRRM, CRFG, CTOT, STOT, PTOT
      REAL meanrl, Vrls, Vrlsm, Vrlm, Vrlmr, Vrlr, Vrlrc, V, Vmin 
      REAL T1, T2, T3
C
C     1.0 Set the values of the local design variables (optional)
C
      Mrls    = DESVAR(1)
      Mrlsm    = DESVAR(2)
      Mrlm    = DESVAR(3)
      Mrlmr     = DESVAR(4)
      Mrlr    = DESVAR(5)
      Mrlrc    = DESVAR(6)
      SRM    = DESVAR(7)
      SFG    = DESVAR(8)
      MRM    = DESVAR(9)
      MFG    = DESVAR(10)
      RRM    = DESVAR(11)
      RFG    = DESVAR(12)  
C
C     2.0 Perform analysis relevant to non-linear constraints and goals
C
      rls = 0.99 + Mrls*(0.000001)
      rlsm = 0.99 + Mrlsm*(0.000001)
      rlm = 0.99 + Mrlm*(0.000001)
      rlmr = 0.99 + Mrlmr*(0.000001)
      rlr = 0.99 + Mrlr*(0.000001)
      rlrc = 0.99 + Mrlrc*(0.000001)
      pmin  = 11
      pmax  = 12
      pave = (1/2)*(pmin+pmax)
      PTmin = 9000
      slmin = 0.957
      slave = 0.9986
      b = 0.05
      ts = 1
      tsm = 0.5 
      tm = 1 
      tmr = 0.5 
      tr = 1 
      trc = 0.5
      zero = 0
      one = 1
      nine = 9
      hcsrm = 0.3 
      scsrm = 0.4 
      hcsfg = 0.3
      scsfg = 0.45
      hcmrm = 0.35
      scmrm = 0.5
      hcmfg = 0.4
      scmfg = 0.55
      hcrrm = 0.45
      scrrm = 0.6
      hcrfg = 0.5
      scrfg = 0.65
      pcs = 1.5 
      pcm = 1.7 
      pcr = 1.8 
      tcsm = 0.8 
      tcmr = 0.9
      tcrc = 1
      DPUSRM = SRM
      DPUSFG = SRM + SFG 
      DPUMRM = SRM + SFG + MRM 
      DPUMFG = SRM + SFG + MRM + MFG 
      DPURRM = SRM + SFG + MRM + MFG + RRM 
      DPURFG = SRM + SFG + MRM + MFG + RRM + RFG
      DPDSRM = SRM + SFG + MRM + MFG + RRM + RFG
      DPDSFG = SFG + MRM + MFG + RRM + RFG 
      DPDMRM = SRM + MFG + RRM + RFG 
      DPDMFG = MFG + RRM + RFG 
      DPDRRM = RRM + RFG 
      DPDRFG = RFG
      SRMT = DPUSRM*ts
      SFGT = DPUSFG*tsm
      MRMT = DPUMRM*tm
      MFGT = DPUMFG*tmr
      RRMT = DPURRM*tr
      RFGT = DPURFG*trc 
      T = SRMT+SFGT+MRMT+MFGT+RRMT+RFGT 
      Tave = 3.2
      a = 1000
      rlt = (exp((Tave+a)/(T+a)-1.004005))**0.3	  
      sl = rls*rlsm*rlm*rlmr*rlr*rlrc*rlt
      p = MAX(pave*(exp(sl-slave))*((sl-slmin)/(slave-slmin)),nine)
      D = 500 + 6400*sl - 640*(p-pmin)
      RFGF = (6200*(pave/p))/((rlt*rlrc)**pave)
      RRMF = (6200*(pave/p))/((rlt*rlrc*rlr)**pave)
      MFGF = (6200*(pave/p))/((rlt*rlrc*rlr*rlmr)**pave)
      MRMF = (6200*(pave/p))/((rlt*rlrc*rlr*rlmr*rlm)**pave)
      SFGF = (6200*(pave/p))/((rlt*rlrc*rlr*rlmr*rlm*rlsm)**pave)
      SRMF = (6200*(pave/p))/(sl**pave)
      RFGD = D*(exp(1-rlt*rlrc))
      RRMD = D*(exp(1-rlt*rlrc*rlr))
      MFGD = D*(exp(1-rlt*rlrc*rlr*rlmr))
      MRMD = D*(exp(1-rlt*rlrc*rlr*rlmr*rlm))
      SFGD = D*(exp(1-rlt*rlrc*rlr*rlmr*rlm*rlsm))
      SRMD = D*(exp(sl))
      THCSRM = (max(SRMF-SRMD, zero))*hcsrm*DPDSRM
      TSCSRM = (max(SRMD-SRMF, zero))*scsrm*DPDSRM 
      CSRM = THCSRM + TSCSRM 
      THCSFG = (max(SFGF-SFGD, zero))*hcsfg*DPDSFG 
      TSCSFG = (max(SFGD-SFGF, zero))*scsfg*DPDSFG 
      CSFG = THCSFG + TSCSFG
      THCMRM = (max(MRMF-MRMD, zero))*hcmrm*DPDMRM 
      TSCMRM = (max(MRMD-MRMF, zero))*scmrm*DPDMRM 
      CMRM = THCMRM + TSCMRM 
      THCMFG = (max(MFGF-MFGD, zero))*hcmfg*DPDMFG
      TSCMFG = (max(MFGD-MFGF, zero))*scmfg*DPDMFG 
      CMFG = THCMFG + TSCMFG
      THCRRM = (max(RRMF-RRMD, zero))*hcrrm*DPDRRM 
      TSCRRM = (max(RRMD-RRMF, zero))*scrrm*DPDRRM
      CRRM = THCRRM + TSCRRM
      THCRFG = (max(RFGF-RFGD, zero))*hcrfg*DPDRFG 
      TSCRFG = (max(RFGD-RFGF, zero))*scrfg*DPDRFG
      CRFG = THCRFG + TSCRFG 
      THSC = CSRM + CSFG + CMRM + CMFG + CRRM + CRFG
      meanrl  = (rls+rlsm+rlm+rlmr+rlr+rlrc)/6
      Vrls = abs(rls-meanrl)
      Vrlsm = abs(rlsm-meanrl)
      Vrlm = abs(rlm-meanrl)
      Vrlmr = abs(rlmr-meanrl)
      Vrlr = abs(rlr-meanrl)
      Vrlrc = abs(rlrc-meanrl)
      V = Vrls + Vrlsm + Vrlm + Vrlmr + Vrlr + Vrlrc
      T1 = 50000
      T2 = 1
      QRFG = DPDRFG*RFGF + (DPURFG-RFG)*RFGD
      QRRM = DPDRRM*RRMF + (DPURRM-RRM)*RRMD
      QMFG = DPDMFG*MFGF + (DPUMFG-MFG)*MFGD
      QMRM = DPDMRM*MRMF + (DPUMRM-MRM)*MRMD
      QSFG = DPDSFG*SFGF + (DPUSFG-SFG)*SFGD 
      QSRM = DPDSRM*SRMF + (DPUSRM-SRM)*SRMD
      TPCS1 = MAX(ABS(DPUSRM-DPDSRM), zero)*QSRM*pcs
      TPCS2 = MAX(one-ABS(DPUSRM-DPDSRM), zero)*QSFG*pcs
      TPCS = TPCS1 + TPCS2
      TTCSM1 = MAX(ABS(DPUSFG-DPDSFG), zero)*QSFG*tcsm 
      TTCSM2 = MAX(one-ABS(DPUSFG-DPDSFG), zero)*QMRM*tcsm
      TTCSM = TTCSM1 + TTCSM2 
      TPCM1 = MAX(ABS(DPUMRM-DPDMRM), zero)*QMRM*pcm 
      TPCM2 = MAX(one-ABS(DPUMRM-DPDMRM), zero)*QMFG*pcm
      TPCM = TPCM1 + TPCM2
      TTCMR1 = MAX(ABS(DPUMFG-DPDMFG), zero)*QMFG*tcmr
      TTCMR2 = MAX(one-ABS(DPUMFG-DPDMFG), zero)*QRRM*tcmr 
      TTCMR = TTCMR1 + TTCMR2 
      TPCR1 = MAX(ABS(DPURRM-DPDRRM), zero)*QRRM*pcr
      TPCR2 = MAX(one-ABS(DPURRM-DPDRRM), zero)*QRFG*pcr
      TPCR = TPCR1 + TPCR2 
      TTCRC1 = MAX(ABS(DPURFG-DPDRFG), zero)*QRFG*tcrc
      TTCRC2 = MAX(one-ABS(DPURFG-DPDRFG), zero)*D*tcrc
      TTCRC = TTCRC1 + TTCRC2 
      TPC = TPCS + TPCM + TPCR 
      TTC = TTCSM + TTCMR + TTCRC
      CTOT = THSC + TPC + TTC
      STOT = p*D
      PTOT = STOT - CTOT 
C

C     3.0 Evaluate non-linear constraints
C
      IF (IPATH .EQ. 1 .OR. IPATH .EQ. 2) THEN

C        slbtml
C
         CONSTR(1) = sl - slmin
C
C        promin
C
         CONSTR(2) = PTOT - PTmin
C
      END IF
C
C     4.0 Evaluate non-linear goals
      IF (IPATH .EQ. 1 .OR. IPATH .EQ. 3) THEN
C        profit goal
C
         GOALS(1) = PTOT/T1 - 1
C
C        Service level goal
C
         GOALS(2) = ((sl-0.99)/(T2-0.99))*(3.8) - 1
C
C        Variance goal
C
         GOALS(3) = V*115
C	  
C
      END IF
C
C     5.0 Return to calling routine
C
      RETURN
      END



      SUBROUTINE USRLIN (MLINCG, NDESV, NLINCO, NLINGO, NOUT,
     &                   DESVAR, COFLIN, RHSLIN)
C
C***  DUMMY ROUTINE.  Not used in the formulation
C
      INTEGER MLINCG, NDESV, NLINCO, NLINGO, NOUT
      REAL DESVAR(NDESV),
     &     COFLIN(MLINCG,NDESV), RHSLIN(NLINCO+NLINGO)
C
      RETURN
      END

