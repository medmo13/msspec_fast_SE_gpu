C
C=======================================================================
C
      FUNCTION SIG2(RJ,JTYP)
C
C  This routine evaluates the mean square displacements.
C
      USE DIM_MOD
C
      USE DEBWAL_MOD , T => TEMP
      USE MASSAT_MOD , XM => XMT
      USE RESEAU_MOD , N1 => NCRIST, N2 => NCENTR, N3 => IBAS, N4 => NAT
     &, A0 => A, R1 => BSURA, R2 => CSURA, UN => UNIT
C
      REAL MJ
C
C
C
      DATA COEF/145.52539/
      DATA RZ2,RZ4,RZ6/1.644934,1.082323,1.017343/
      DATA PIV/3.14159265/
C
C  Corrected version (msspec_ML, 2026-10): the original truncated the
C  sums at 8 terms and used a small-argument polynomial, which gives
C  negative (and huge) mean square displacements for QD*RJ*T/TD >~ 1 and
C  then overflowing Debye-Waller factors. Here
C     COMP-U**6*X2 = sum_{n>=1} 1/(n**2+U**2) = (PI*U*coth(PI*U)-1)/(2*U**2)
C  exactly, and the Boltzmann sums run until EXP(-N*A) < 1E-8.
C
      T0=T
      IF(T0.LT.0.01) T0=0.01
      A=TD/T0
      BJ=QD*RJ
      U=BJ/A
      U2=U*U
      MJ=XM(JTYP)
      C=COEF/(2.*MJ*TD)
      NMAX=MIN(400,INT(18.4/A)+2)
      X1=0.
      X3=0.
      X4=0.
      DO 10 N=1,NMAX
        Z=FLOAT(N)
        EZ=EXP(-Z*A)
        X1=X1+EZ*((A/Z)+(1./(Z*Z)))
        X3=X3+EZ*Z/(Z*Z+U2)
        X4=X4+EZ/(Z*Z+U2)
  10  CONTINUE
      IF(U.LT.0.05) THEN
        S=RZ2-U2*RZ4+U2*U2*RZ6
      ELSE
        S=(PIV*U/TANH(PIV*U)-1.)/(2.*U2)
      ENDIF
      IF(BJ.LT.1.E-3) THEN
        P2=-1.
        SBJ=1.
      ELSE
        P2=-2.*(1.-COS(BJ))/(BJ*BJ)
        SBJ=SIN(BJ)/BJ
      ENDIF
      P1=1.+4.*(RZ2-X1)/(A*A)
      P3=-4.*S/(A*A)
      P4=4.*SBJ*X3/A
      P5=4.*COS(BJ)*X4/(A*A)
      SIG2=C*(P1+P2+P3+P4+P5)/(A0*A0)
C
      RETURN
C
      END
