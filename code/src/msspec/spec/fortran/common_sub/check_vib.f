C
C=======================================================================
C
      SUBROUTINE CHECK_VIB(NAT2)
C
C  This subroutines checks the geometrical environment of each atom
C     to identify those which can move "freely" in one direction, in
C     order to see whether the mean square displacement in this
C     direction is of bulk type or surface type
C
C  An atom is considered to move freely in one direction if no other
C     atom is present in the tetragonal cell of height ALENGTH * A
C     and base edge 2 * A, whose base is centered on the atom considered
C
C  Only prototypical atoms are considered as all equivalent atoms are
C     in the same geometrical environment
C
C  Surface-like atoms are then identified as having I_FREE = 1
C
C                                     Last modified : 24 Apr 2013
C
      USE DIM_MOD
C
      USE COOR_MOD , COORD => SYM_AT
      USE OUTUNITS_MOD
      USE VIBRAT_MOD
C
      INTEGER NSUR(NATP_M)
      INTEGER, ALLOCATABLE :: IDX_Z(:)
      INTEGER K,M_H,P_H,C_H,IDX_TMP,I_LO,I_HI,I_MID
      REAL Z_KEY,ZHI_CUT,ZLO_CUT
C
      DATA SMALL /0.0001/
C
      ALENGTH=4.
      ZHI_CUT=SQRT(ALENGTH+SMALL)
C
C.................... Checking the z direction ....................
C
      WRITE(IUO1,11)
      N_SUR=0
C
      IF(NAT2.LE.1) THEN
        DO JTYP=1,N_PROT
          I_FREE(JTYP)=1
          N_SUR=N_SUR+1
          NSUR(N_SUR)=JTYP
        ENDDO
        WRITE(IUO1,12) (NSUR(J),J=1,N_SUR)
        RETURN
      ENDIF
C
C  Sort atom indices by ascending Z via O(N log N) heapsort
C
      ALLOCATE(IDX_Z(NAT2))
      DO K=1,NAT2
        IDX_Z(K)=K
      ENDDO
C
      DO K=NAT2/2,1,-1
        P_H=K
        IDX_TMP=IDX_Z(P_H)
        Z_KEY=COORD(3,IDX_TMP)
   20   CONTINUE
        C_H=2*P_H
        IF(C_H.GT.NAT2) GOTO 21
        IF(C_H.LT.NAT2) THEN
          IF(COORD(3,IDX_Z(C_H+1)).GT.COORD(3,IDX_Z(C_H))) C_H=C_H+1
        ENDIF
        IF(COORD(3,IDX_Z(C_H)).GT.Z_KEY) THEN
          IDX_Z(P_H)=IDX_Z(C_H)
          P_H=C_H
          GOTO 20
        ENDIF
   21   CONTINUE
        IDX_Z(P_H)=IDX_TMP
      ENDDO
C
      DO M_H=NAT2,2,-1
        IDX_TMP=IDX_Z(M_H)
        IDX_Z(M_H)=IDX_Z(1)
        P_H=1
        Z_KEY=COORD(3,IDX_TMP)
   22   CONTINUE
        C_H=2*P_H
        IF(C_H.GT.M_H-1) GOTO 23
        IF(C_H.LT.M_H-1) THEN
          IF(COORD(3,IDX_Z(C_H+1)).GT.COORD(3,IDX_Z(C_H))) C_H=C_H+1
        ENDIF
        IF(COORD(3,IDX_Z(C_H)).GT.Z_KEY) THEN
          IDX_Z(P_H)=IDX_Z(C_H)
          P_H=C_H
          GOTO 22
        ENDIF
   23   CONTINUE
        IDX_Z(P_H)=IDX_TMP
      ENDDO
C
C  Loop on the prototypical atoms
C
      DO JTYP=1,N_PROT
C
        I_FREE(JTYP)=0
        JAT0=NCORR(1,JTYP)
        XA=COORD(1,JAT0)
        YA=COORD(2,JAT0)
        ZA=COORD(3,JAT0)
        ZLO_CUT=ZA+SMALL
C
C  Binary search for first atom with Z >= ZA + SMALL
C
        I_LO=1
        I_HI=NAT2+1
   30   IF(I_LO.LT.I_HI) THEN
          I_MID=(I_LO+I_HI)/2
          IF(COORD(3,IDX_Z(I_MID)).LT.ZLO_CUT) THEN
            I_LO=I_MID+1
          ELSE
            I_HI=I_MID
          ENDIF
          GOTO 30
        ENDIF
C
C  Scan only the Z-window (ZA+SMALL, ZA+SQRT(ALENGTH+SMALL))
C
        I_ACC=0
C
        DO K=I_LO,NAT2
C
          JAT=IDX_Z(K)
          IF(JAT.EQ.JAT0) CYCLE
C
          Z=COORD(3,JAT)
          IF((Z-ZA).GE.ZHI_CUT) EXIT
C
          X=COORD(1,JAT)
          Y=COORD(2,JAT)
C
C  Lateral and vertical distances between the two atoms
C
          D_LAT=(X-XA)*(X-XA)+(Y-YA)*(Y-YA)
          D_VER=(Z-ZA)*(Z-ZA)
C
          IF(D_VER.LT.(ALENGTH+SMALL)) THEN
            IF(D_LAT.LT.(1.+SMALL)) THEN
              I_ACC=1
              EXIT
            ENDIF
          ENDIF
C
        ENDDO
C
        IF(I_ACC.EQ.0) THEN
          I_FREE(JTYP)=1
          N_SUR=N_SUR+1
          NSUR(N_SUR)=JTYP
        ENDIF
C
      ENDDO
C
      DEALLOCATE(IDX_Z)
C
      WRITE(IUO1,12) (NSUR(J),J=1,N_SUR)
C
  11  FORMAT(//,18X,'SURFACE-LIKE ATOMS FOR MSD CALCULATIONS: ',/)
  12  FORMAT(20X,I5,2X,I5,2X,I5,2X,I5,2X,I5,2X,I5,2X,I5)
C
      RETURN
C
      END
