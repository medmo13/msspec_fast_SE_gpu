C
C=======================================================================
C
      SUBROUTINE ORDRE(NINI,VALINI,NFIN,VALFIN)
C
C  Given a set of **real** numbers VALINI, this routine orders them and
C       suppresses the values appearing more than once. The remaining
C       values are stored in VALFIN.
C
C       VALINI(K+1).GT.VALINI(K) : decreasing order
C       VALINI(K+1).LT.VALINI(K) : increasing order
C
C
      INTEGER NINI,NFIN,J,K,M,P,C,N
      REAL R1,VAL
      DIMENSION VALINI(NINI),VALFIN(NINI)
C
      DATA SMALL /0.00001/
C
      IF(NINI.LE.0) THEN
        NFIN=0
        RETURN
      ENDIF
      IF(NINI.EQ.1) THEN
        VALFIN(1)=VALINI(1)
        NFIN=1
        RETURN
      ENDIF
C
C  In-place O(N log N) descending heapsort (min-heap then pop to end)
C
      N=NINI
      DO J=N/2,1,-1
        P=J
        VAL=VALINI(P)
  110   CONTINUE
        C=2*P
        IF(C.GT.N) GOTO 120
        IF(C.LT.N) THEN
          IF(VALINI(C+1).LT.VALINI(C)) C=C+1
        ENDIF
        IF(VALINI(C).LT.VAL) THEN
          VALINI(P)=VALINI(C)
          P=C
          GOTO 110
        ENDIF
  120   CONTINUE
        VALINI(P)=VAL
      ENDDO
C
      DO M=N,2,-1
        R1=VALINI(1)
        VALINI(1)=VALINI(M)
        VALINI(M)=R1
        P=1
        VAL=VALINI(1)
  130   CONTINUE
        C=2*P
        IF(C.GT.M-1) GOTO 140
        IF(C.LT.M-1) THEN
          IF(VALINI(C+1).LT.VALINI(C)) C=C+1
        ENDIF
        IF(VALINI(C).LT.VAL) THEN
          VALINI(P)=VALINI(C)
          P=C
          GOTO 130
        ENDIF
  140   CONTINUE
        VALINI(P)=VAL
      ENDDO
C
      JFIN=1
      VALFIN(1)=VALINI(1)
      DO J=1,NINI-1
        IF(ABS(VALFIN(JFIN)-VALINI(J+1)).GT.SMALL) THEN
          JFIN=JFIN+1
          VALFIN(JFIN)=VALINI(J+1)
        ENDIF
      ENDDO
      NFIN=JFIN
C
      RETURN
C
      END
