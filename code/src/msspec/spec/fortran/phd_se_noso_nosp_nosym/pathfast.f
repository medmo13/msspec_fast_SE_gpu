C
C=======================================================================
C
C  Grouped accumulation of the path operator TAU (msspec_ML, 2026-10).
C
C  For Rehr-Albers order NO=1 the contribution of a path (JORDP >= 2) to
C  TAU(LJ,MJ ; LF,MF ; last atom) factorises into
C     - an emitter-side part, which depends on the first segment only,
C     - the chain matrix H (product of the scattering matrices F),
C     - a detector-side part, which depends on the LAST SEGMENT
C       (previous atom -> last atom) only.
C  PATHACC therefore adds, for every path, the small (rows x 3) matrix
C     COEF * R1(row,MU1) * H(MUJ,MU1)
C  to a buffer indexed by the last segment, and PATHFAST_FLUSH applies the
C  expensive detector-side expansion (rotation matrices, Hankel factors,
C  all LJ,MJ) ONCE per last segment instead of once per path.
C  Rehr-Albers orders NO=2,3 (2026-11): the same factorisation holds in
C  the lambda=(mu,nu) basis (|mu|+2nu<=NO, NLAM=(NO+1)(NO+2)/2 terms).
C  R1 then carries the emitter-side lambda index (mu1,nu1), the chain
C  matrix H(lambdaJ,lambda1) is used in full, the buffer is indexed by
C  lambdaJ=LBD(muJ,nuJ) and the flush applies the general detector-side
C  sums of PATHOP (RLMIJ(muJ,MJ,LJ)*HLMIJ(nuJ,LJ)).  NO=1 keeps its own
C  (mu-only, index -1:1) code path unchanged: it lives in PATHACC1 and
C  PATHFAST_FLUSH1 (the original routines); PATHACC and PATHFAST_FLUSH only
C  dispatch on NO (NO=1 to the originals, NO=2,3 to PATHACC_G and
C  PATHFAST_FLUSH_G).  I_NO>0 stays OFF.
C  The result is the same sum as in PATHOP (up to the order of the
C  additions); PATHOP itself is untouched and still used when the
C  conditions in PATHFAST_INIT are not met.
C
      MODULE PATHFAST_MOD
        IMPLICIT NONE
        LOGICAL :: PF_ON = .FALSE.
        LOGICAL :: PF_EDGEDP = .FALSE.
        LOGICAL :: PF_ORD_ON = .FALSE.
        INTEGER :: PF_NROW = 0
        INTEGER :: PF_NO = 1
        INTEGER :: PF_NLAM = 3
        INTEGER :: PF_NAT = 0
        INTEGER :: PF_NTHREADS = 1
        INTEGER :: PF_ORD_MAX = 0
        INTEGER :: PF_ROWOFF(0:20)
        CHARACTER(LEN=512) :: PF_ORD_FILE = ''
        LOGICAL :: PF_GPU_LAZY_Q = .FALSE.
        LOGICAL :: PF_GPU_Q_READY = .FALSE.
        LOGICAL :: PF_SP_READY = .FALSE.
        INTEGER :: PF_GPU_NL = 0
        INTEGER :: PF_GPU_KM = 0
        INTEGER, ALLOCATABLE, DIMENSION(:) :: PF_GPU_LIST, PF_GPU_ATY
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: PF_SP_TAU_ADD
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: PF_Q
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: PF_TAU_ORD
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: PF_R1
        COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: PF_RHO
        REAL, ALLOCATABLE, DIMENSION(:,:) :: PF_TH, PF_PH
        INTEGER, ALLOCATABLE, DIMENSION(:,:) :: PF_JT
        LOGICAL, ALLOCATABLE, DIMENSION(:,:) :: PF_USED
        INTEGER, ALLOCATABLE, DIMENSION(:) :: PF_FIRST_T
      END MODULE PATHFAST_MOD
C
C=======================================================================
C
      SUBROUTINE PATHFAST_ENSURE_Q()
      USE PATHFAST_MOD
      IF(.NOT.ALLOCATED(PF_Q)) THEN
        IF(PF_NO.EQ.1) THEN
          ALLOCATE(PF_Q(PF_NROW,-1:1,PF_NAT,PF_NAT,0:PF_NTHREADS-1))
        ELSE
          ALLOCATE(PF_Q(PF_NROW,1:PF_NLAM,PF_NAT,PF_NAT,0:PF_NTHREADS-1)
     &)
        ENDIF
        PF_Q=(0.,0.)
      ENDIF
      IF(.NOT.ALLOCATED(PF_RHO)) THEN
        ALLOCATE(PF_RHO(PF_NAT,PF_NAT),PF_TH(PF_NAT,PF_NAT),
     &           PF_PH(PF_NAT,PF_NAT),PF_JT(PF_NAT,PF_NAT),
     &           PF_USED(PF_NAT,PF_NAT))
        PF_USED=.FALSE.
      ENDIF
      PF_GPU_LAZY_Q=.FALSE.
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_INIT(NAT,NPATHP_,I_REN_,I_CP_,NO_,IJ_,NPROT_)
C
      USE DIM_MOD
      USE APPROX_MOD, ONLY : NDIF
      USE INIT_L_MOD
      USE RA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
      USE ISO_C_BINDING, ONLY: C_INT
C
      INTEGER NAT,NPATHP_,I_REN_,I_CP_,NO_,IJ_,NPROT_,NTHREAD
      INTEGER LF,JT,NR,TREAD,NSLOT,ENVL,ENVST,ORDLEN,ORDSTAT
      INTEGER EFL,EFS,EGL,EGS,RCLEN,RCSTAT,RCIOS
      DOUBLE PRECISION RCUT_VAL
      LOGICAL LAZY_Q
      CHARACTER*8 SETTING,ENVS,ENVF,ENVG
      CHARACTER*32 RCENV
      CHARACTER*512 ORDENV
      INTEGER SLEN,SSTAT
      CHARACTER*64 PF_MSG
C
      INTERFACE
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_IS_BUILT()
     &    BIND(C,NAME='edgedp_gpu_is_built')
          USE ISO_C_BINDING, ONLY: C_INT
        END FUNCTION EDGEDP_GPU_IS_BUILT
      END INTERFACE
C
      PF_MSG='PATHFAST regrouping: OFF (env)'
      PF_ON=.FALSE.
      PF_GPU_LAZY_Q=.FALSE.
      PF_GPU_Q_READY=.FALSE.
      PF_SP_READY=.FALSE.
      IF(ALLOCATED(PF_SP_TAU_ADD)) DEALLOCATE(PF_SP_TAU_ADD)
      PF_ORD_ON=.FALSE.
      PF_ORD_MAX=0
      PF_ORD_FILE=''
      SETTING='1'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_PATHFAST',SETTING,SLEN,
     &SSTAT)
      IF(SSTAT.EQ.0.AND.SLEN.GT.0) THEN
        IF(SETTING(1:1).EQ.'0') THEN
          PF_MSG='PATHFAST regrouping: OFF MSSPEC_PATHFAST=0'
          GOTO 999
        ENDIF
      ENDIF
      IF(NPATHP_.NE.0) THEN
        WRITE(PF_MSG,9001) NPATHP_
        GOTO 999
      ENDIF
      IF(I_CP_.NE.0) THEN
        PF_MSG='PATHFAST regrouping: OFF I_CP!=0'
        GOTO 999
      ENDIF
C  RA48 2026-11-30: gate raised from NO<=3 to NO<=8 (the lambda-basis
C  code below is general in NO; 8 is the MsSpec limit of RA_cutoff).
      IF((NO_.LT.1).OR.(NO_.GT.8)) THEN
        PF_MSG='PATHFAST regrouping: OFF RA truncation NO<1 or NO>8'
        GOTO 999
      ENDIF
      IF(I_NO.NE.0) THEN
        PF_MSG='PATHFAST regrouping: OFF RA damping I_NO!=0'
        GOTO 999
      ENDIF
      IF(IJ_.NE.1) THEN
        PF_MSG='PATHFAST regrouping: OFF IJ!=1'
        GOTO 999
      ENDIF
      DO JT=1,NPROT_
        IF(N_RA(JT).NE.NO_) THEN
          WRITE(PF_MSG,9002) JT,N_RA(JT)
          GOTO 999
        ENDIF
      ENDDO
      NR=0
      DO LF=0,20
        PF_ROWOFF(LF)=0
      ENDDO
      DO LF=LF1,LF2,ISTEP_LF
        PF_ROWOFF(LF)=NR
        NR=NR+2*LF+1
      ENDDO
      PF_NROW=NR
      PF_NAT=NAT
      NTHREAD = OMP_GET_MAX_THREADS()
C  With the edge recursion only slot 0 of PF_Q is written: one slot
C  (PATHFAST_GROW restores one per thread if path enumeration runs).
      NSLOT = NTHREAD
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP',ENVS,ENVL,ENVST)
      IF(ENVST.EQ.0.AND.ENVL.GE.1) THEN
        IF(ENVS(1:1).EQ.'1') NSLOT = 1
      ENDIF
      PF_NTHREADS = NSLOT
      IF(ALLOCATED(PF_Q)) DEALLOCATE(PF_Q)
      IF(ALLOCATED(PF_R1)) DEALLOCATE(PF_R1)
      IF(ALLOCATED(PF_RHO)) DEALLOCATE(PF_RHO)
      IF(ALLOCATED(PF_TH)) DEALLOCATE(PF_TH)
      IF(ALLOCATED(PF_PH)) DEALLOCATE(PF_PH)
      IF(ALLOCATED(PF_JT)) DEALLOCATE(PF_JT)
      IF(ALLOCATED(PF_USED)) DEALLOCATE(PF_USED)
      IF(ALLOCATED(PF_FIRST_T)) DEALLOCATE(PF_FIRST_T)
      PF_NO=NO_
      PF_NLAM=(NO_+1)*(NO_+2)/2
      LAZY_Q=.FALSE.
      RCUT_VAL=0.D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_RCUT',RCENV,RCLEN,
     &RCSTAT)
      IF(RCSTAT.EQ.0.AND.RCLEN.GE.1) THEN
        READ(RCENV(1:RCLEN),*,IOSTAT=RCIOS) RCUT_VAL
        IF(RCIOS.NE.0) RCUT_VAL=0.D0
      ENDIF
      IF(ENVST.EQ.0.AND.ENVL.GE.1) THEN
        IF(ENVS(1:1).EQ.'1'.AND.NDIF.GE.2) THEN
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_FACT',ENVF,EFL,
     &EFS)
          IF(EFS.EQ.0.AND.EFL.GE.1.AND.ENVF(1:1).EQ.'1') THEN
            IF(RCUT_VAL.GT.0.D0) THEN
              LAZY_Q=.TRUE.
            ELSEIF(EDGEDP_GPU_IS_BUILT().EQ.1) THEN
              LAZY_Q=.TRUE.
              CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_GPU',ENVG,
     &EGL,EGS)
              IF(EGS.EQ.0.AND.EGL.GE.1) THEN
                IF(ENVG(1:1).EQ.'0') LAZY_Q=.FALSE.
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      IF(NO_.EQ.1) THEN
        IF(.NOT.LAZY_Q) ALLOCATE(PF_Q(NR,-1:1,NAT,NAT,0:NSLOT-1))
        ALLOCATE(PF_R1(NR,-1:1,0:NTHREAD-1))
      ELSE
        IF(.NOT.LAZY_Q) ALLOCATE(PF_Q(NR,1:PF_NLAM,NAT,NAT,0:NSLOT-1))
        ALLOCATE(PF_R1(NR,1:PF_NLAM,0:NTHREAD-1))
      ENDIF
      ALLOCATE(PF_FIRST_T(0:NTHREAD-1))
      IF(.NOT.LAZY_Q) THEN
        ALLOCATE(PF_RHO(NAT,NAT))
        ALLOCATE(PF_TH(NAT,NAT))
        ALLOCATE(PF_PH(NAT,NAT))
        ALLOCATE(PF_JT(NAT,NAT))
        ALLOCATE(PF_USED(NAT,NAT))
        PF_Q=(0.,0.)
        PF_USED=.FALSE.
      ELSE
        PF_GPU_LAZY_Q=.TRUE.
      ENDIF
      PF_R1=(0.,0.)
      PF_FIRST_T=0
      PF_ON=.TRUE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_ORDER_AMP',ORDENV,
     &ORDLEN,ORDSTAT)
      IF(ALLOCATED(PF_TAU_ORD)) DEALLOCATE(PF_TAU_ORD)
      IF(ORDSTAT.EQ.0.AND.ORDLEN.GE.1) THEN
        ALLOCATE(PF_TAU_ORD(LINMAX,LINFMAX,NAT,1:NDIF))
        PF_TAU_ORD=(0.,0.)
        PF_ORD_MAX=NDIF
        PF_ORD_FILE=TRIM(ORDENV)
        PF_ORD_ON=.TRUE.
      ENDIF
      PF_MSG='PATHFAST regrouping: ON'
      PRINT '(A,I3,A,I3,A,I3,A,I4,A,F10.2,A)','PATHFAST buffers: NO=',
     &NO_,' NLAM=',PF_NLAM,' NROW=',NR,' atoms=',NAT,' PF_Q MB total ',
     &8.*FLOAT(NR)*FLOAT(PF_NLAM)*FLOAT(NAT)*FLOAT(NAT)*FLOAT(NSLOT)
     &/1.E6,' '
      GOTO 999
C
  999   CONTINUE
      PRINT '(A)', PF_MSG
      RETURN
 9001 FORMAT('PATHFAST regrouping: OFF NPATHP=',I8)
 9002 FORMAT('PATHFAST regrouping: OFF RA!=NO atom',I4,' N_RA=',I4)
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
C  Dispatch: NO=1 -> original PATHACC1, NO=2,3 -> PATHACC_G
C
      USE DIM_MOD
      USE PATHFAST_MOD
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
      IF(PF_NO.EQ.1) THEN
        CALL PATHACC1(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
      ELSE
        CALL PATHACC_G(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC_G(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE C_RENORM_MOD
      USE EXPFAC_MOD
      USE EXTREM_MOD
      USE INIT_L_MOD
      USE INIT_J_MOD
      USE LBD_MOD
      USE LINLBD_MOD
      USE OUTUNITS_MOD
      USE PATH_MOD
      USE PRINTP_MOD
      USE RA_MOD
      USE RENORM_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TESTS_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
C
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE,TID
      INTEGER NU1,MU1G,NU1MX,MU1MX,NUJ,MUJ2,LAMJ,LAM1
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
C
      COMPLEX H(NLAMBDA_M,NLAMBDA_M)
      COMPLEX G(NLAMBDA_M,NLAMBDA_M)
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX SUM_1,COEF,OVK,EXP_F,CFM
      COMPLEX ACCG
      COMPLEX ONEC,ZEROC
C
      ZEROC=(0.,0.)
      ONEC=(1.,0.)
      KAT=JPOS(JORDP-1,3)
      JAT=JPOS(JORDP,3)
      JTYP=JPOS(JORDP,1)
      IFIRST=JPOS(1,3)
C
C  Emitter-side matrix R1(row,MU1), cached for the current first segment
C
      TID=OMP_GET_THREAD_NUM()
      IF(IFIRST.NE.PF_FIRST_T(TID)) THEN
C  General Rehr-Albers order: R1(row,lambda1), lambda1=LBD(mu1,nu1) with
C  nu1<=MIN(LF,NO/2), |mu1|<=MIN(LF-nu1,NO-2*nu1) (as in PATHOP)
        NN=NO
        IF(NO.GT.LF2) NN=LF2
        CALL POLHAN(ISPHER,NN,LF2,RHO01,HLM01)
        EXP_F=CEXP((0.,1.)*PHI01)
        DO LF=LF1,LF2,ISTEP_LF
          NU1MX=MIN(LF,NO/2)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            IF(MFS.GE.0) THEN
              CFM=ONEC
              DO IM=1,MFS
                CFM=CFM*EXP_F
              ENDDO
            ELSE
              CFM=ONEC
              DO IM=1,-MFS
                CFM=CFM*CONJG(EXP_F)
              ENDDO
            ENDIF
            DO LAM1=1,PF_NLAM
              PF_R1(IROW,LAM1,TID)=ZEROC
            ENDDO
            DO NU1=0,NU1MX
              MU1MX=MIN(LF-NU1,NO-NU1-NU1)
              DO MU1G=-MU1MX,MU1MX
                LAM1=LBD(MU1G,NU1)
                IF(ISPEED.EQ.1) THEN
                  PF_R1(IROW,LAM1,TID)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1G)
     &+NU1,LF)*RLM01(MU1G,MFS,LF)
                ELSE
                  PF_R1(IROW,LAM1,TID)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1G
     &)+NU1,LF)*RLM01(MU1G,MFS,LF)
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        PF_FIRST_T(TID)=IFIRST
      ENDIF
C
C  Attenuation along the path
C
      OVK=(1.,0.)/VK(JE)
      COEF=CEX(1)*OVK
      DO JSC=2,JORDP
        COEF=COEF*CEXDW(JSC)
      ENDDO
      IF(I_REN.GE.1) COEF=COEF*C_REN(JORDP)
C
C  L-independent part H of the chain (same construction as in PATHOP)
C
      LBD1M1=LBDM(1,1)
      LBD1M2=LBDM(2,1)
      IF(JORDP.GE.3) THEN
        DO JPAT=2,JORDP-1
          LBD2M=LBDM(1,JPAT)
          LBD3M=LBDM(2,JPAT)
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA3=1,LBD3M
              SUM_1=ZEROC
              DO LAMBDA2=1,LBD2M
                IF(JPAT.GT.2) THEN
                  SUM_1=SUM_1+H(LAMBDA2,LAMBDA1)*F(1,LAMBDA3,LAMBDA2,JPA
     &T)
                ELSE
                  SUM_1=SUM_1+F(1,LAMBDA2,LAMBDA1,1)*F(1,LAMBDA3,LAMBDA2
     &,2)
                ENDIF
              ENDDO
              G(LAMBDA3,LAMBDA1)=SUM_1
            ENDDO
          ENDDO
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA2=1,LBD3M
              H(LAMBDA2,LAMBDA1)=G(LAMBDA2,LAMBDA1)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LAMBDA1=1,LBD1M1
          DO LAMBDA2=1,LBD1M2
            H(LAMBDA2,LAMBDA1)=F(1,LAMBDA2,LAMBDA1,1)
          ENDDO
        ENDDO
      ENDIF
C
C  General order: Q(row,lambdaJ) += COEF*SUM_lambda1 R1(row,lambda1)*
C  H(lambdaJ,lambda1) (lambda1 restricted to the valid set of this LF)
        IF(.NOT.PF_USED(KAT,JAT)) THEN
C$OMP CRITICAL(PFUSED)
          IF(.NOT.PF_USED(KAT,JAT)) THEN
            PF_RHO(KAT,JAT)=RHOIJ
            PF_TH(KAT,JAT)=THIJ
            PF_PH(KAT,JAT)=PHIIJ
            PF_JT(KAT,JAT)=JTYP
            PF_USED(KAT,JAT)=.TRUE.
          ENDIF
C$OMP END CRITICAL(PFUSED)
        ENDIF
        DO LF=LF1,LF2,ISTEP_LF
          NU1MX=MIN(LF,NO/2)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            DO LAMJ=1,PF_NLAM
              ACCG=ZEROC
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  ACCG=ACCG+PF_R1(IROW,LAM1,TID)*H(LAMJ,LAM1)
                ENDDO
              ENDDO
              PF_Q(IROW,LAMJ,KAT,JAT,TID)=PF_Q(IROW,LAMJ,KAT,JAT,TID)+
     &COEF*ACCG
            ENDDO
          ENDDO
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHACC1(JPOS,JORDP,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ)
C
      USE DIM_MOD
C
      USE APPROX_MOD
      USE C_RENORM_MOD
      USE EXPFAC_MOD
      USE EXTREM_MOD
      USE INIT_L_MOD
      USE INIT_J_MOD
      USE LBD_MOD
      USE LINLBD_MOD
      USE OUTUNITS_MOD
      USE PATH_MOD
      USE PRINTP_MOD
      USE RA_MOD
      USE RENORM_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TESTS_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE OMP_LIB
C
      INTEGER JPOS(NDIF_M,3)
      INTEGER JORDP,JE,TID
      COMPLEX RHO01,RHOIJ
      REAL PHI01,THIJ,PHIIJ
C
      COMPLEX H(NLAMBDA_M,NLAMBDA_M)
      COMPLEX G(NLAMBDA_M,NLAMBDA_M)
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX SUM_1,COEF,OVK,EXP_F,CFM,XM(-1:1,-1:1),ACC
      COMPLEX ONEC,ZEROC
C
      ZEROC=(0.,0.)
      ONEC=(1.,0.)
      KAT=JPOS(JORDP-1,3)
      JAT=JPOS(JORDP,3)
      JTYP=JPOS(JORDP,1)
      IFIRST=JPOS(1,3)
C
C  Emitter-side matrix R1(row,MU1), cached for the current first segment
C
      TID=OMP_GET_THREAD_NUM()
      IF(IFIRST.NE.PF_FIRST_T(TID)) THEN
        NN=NO
        IF(NO.GT.LF2) NN=LF2
        CALL POLHAN(ISPHER,NN,LF2,RHO01,HLM01)
        EXP_F=CEXP((0.,1.)*PHI01)
        DO LF=LF1,LF2,ISTEP_LF
          MU1MAX=MIN(LF,1)
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            IF(MFS.GE.0) THEN
              CFM=ONEC
              DO IM=1,MFS
                CFM=CFM*EXP_F
              ENDDO
            ELSE
              CFM=ONEC
              DO IM=1,-MFS
                CFM=CFM*CONJG(EXP_F)
              ENDDO
            ENDIF
            DO MU1=-1,1
              IF(ABS(MU1).LE.MU1MAX) THEN
                IF(ISPEED.EQ.1) THEN
                  PF_R1(IROW,MU1,TID)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1),
     &LF)*RLM01(MU1,MFS,LF)
                ELSE
                  PF_R1(IROW,MU1,TID)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1),
     &LF)*RLM01(MU1,MFS,LF)
                ENDIF
              ELSE
                PF_R1(IROW,MU1,TID)=ZEROC
              ENDIF
            ENDDO
          ENDDO
        ENDDO
        PF_FIRST_T(TID)=IFIRST
      ENDIF
C
C  Attenuation along the path
C
      OVK=(1.,0.)/VK(JE)
      COEF=CEX(1)*OVK
      DO JSC=2,JORDP
        COEF=COEF*CEXDW(JSC)
      ENDDO
      IF(I_REN.GE.1) COEF=COEF*C_REN(JORDP)
C
C  L-independent part H of the chain (same construction as in PATHOP)
C
      LBD1M1=LBDM(1,1)
      LBD1M2=LBDM(2,1)
      IF(JORDP.GE.3) THEN
        DO JPAT=2,JORDP-1
          LBD2M=LBDM(1,JPAT)
          LBD3M=LBDM(2,JPAT)
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA3=1,LBD3M
              SUM_1=ZEROC
              DO LAMBDA2=1,LBD2M
                IF(JPAT.GT.2) THEN
                  SUM_1=SUM_1+H(LAMBDA2,LAMBDA1)*F(1,LAMBDA3,LAMBDA2,JPA
     &T)
                ELSE
                  SUM_1=SUM_1+F(1,LAMBDA2,LAMBDA1,1)*F(1,LAMBDA3,LAMBDA2
     &,2)
                ENDIF
              ENDDO
              G(LAMBDA3,LAMBDA1)=SUM_1
            ENDDO
          ENDDO
          DO LAMBDA1=1,LBD1M1
            DO LAMBDA2=1,LBD3M
              H(LAMBDA2,LAMBDA1)=G(LAMBDA2,LAMBDA1)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LAMBDA1=1,LBD1M1
          DO LAMBDA2=1,LBD1M2
            H(LAMBDA2,LAMBDA1)=F(1,LAMBDA2,LAMBDA1,1)
          ENDDO
        ENDDO
      ENDIF
C
C  Chain matrix restricted to MU1,MUJ in -1..1 (LMAX of the last atom
C  limits MUJ)
C
      LMJ=LMAX(JTYP,JE)
      MUJM=MIN(LMJ,1)
      DO MUJ=-MUJM,MUJM
        DO MU1=-1,1
          XM(MU1,MUJ)=ZEROC
        ENDDO
      ENDDO
      DO MUJ=-MUJM,MUJM
        LAMBDAJ=LBD(MUJ,0)
        DO MU1=-1,1
          XM(MU1,MUJ)=H(LAMBDAJ,LBD(MU1,0))
        ENDDO
      ENDDO
C
C  Accumulation into the last-segment buffer
C
      IF(.NOT.PF_USED(KAT,JAT)) THEN
C$OMP CRITICAL(PFUSED)
        IF(.NOT.PF_USED(KAT,JAT)) THEN
          PF_RHO(KAT,JAT)=RHOIJ
          PF_TH(KAT,JAT)=THIJ
          PF_PH(KAT,JAT)=PHIIJ
          PF_JT(KAT,JAT)=JTYP
          PF_USED(KAT,JAT)=.TRUE.
        ENDIF
C$OMP END CRITICAL(PFUSED)
      ENDIF
      DO LF=LF1,LF2,ISTEP_LF
        MU1MAX=MIN(LF,1)
        DO MFS=-LF,LF
          IROW=PF_ROWOFF(LF)+MFS+LF+1
          DO MUJ=-MUJM,MUJM
            ACC=ZEROC
            DO MU1=-MU1MAX,MU1MAX
              ACC=ACC+PF_R1(IROW,MU1,TID)*XM(MU1,MUJ)
            ENDDO
            PF_Q(IROW,MUJ,KAT,JAT,TID)=PF_Q(IROW,MUJ,KAT,JAT,TID)+
     &COEF*ACC
          ENDDO
        ENDDO
      ENDDO
C
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH1(TAU,JE)
C
      USE DIM_MOD
      USE PATHFAST_MOD
      IMPLICIT NONE
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
C
      IF(.NOT.PF_ON) RETURN
      IF(.NOT.ALLOCATED(PF_Q)) THEN
        PF_ON=.FALSE.
        RETURN
      ENDIF
      CALL PATHFAST_FLUSH_CORE(TAU,JE,.TRUE.)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_GROW()
C  One PF_Q slot per thread (path enumeration after an edge recursion
C  that did not run); slot 0 is kept.
      USE PATHFAST_MOD
      USE OMP_LIB
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: QN
      INTEGER NT
      NT=OMP_GET_MAX_THREADS()
      IF(.NOT.ALLOCATED(PF_Q)) THEN
        IF(PF_GPU_LAZY_Q) THEN
          PF_NTHREADS=NT
          CALL PATHFAST_ENSURE_Q()
        ENDIF
        RETURN
      ENDIF
      IF(PF_NTHREADS.GE.NT) RETURN
      ALLOCATE(QN(SIZE(PF_Q,1),LBOUND(PF_Q,2):UBOUND(PF_Q,2),
     &SIZE(PF_Q,3),SIZE(PF_Q,4),0:NT-1))
      QN=(0.,0.)
      QN(:,:,:,:,0)=PF_Q(:,:,:,:,0)
      CALL MOVE_ALLOC(QN,PF_Q)
      PF_NTHREADS=NT
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH(TAU,JE)
C
C  Dispatch: GPU resident flush -> GPU; NO=1 -> PATHFAST_FLUSH1;
C  NO=2..8 -> PATHFAST_FLUSH_G
C
      USE DIM_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE PATHFAST_MOD
      USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT_COMPLEX
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
      INTEGER(C_INT) :: GSTAT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: TAU_ADD
      INTERFACE
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_FLUSH_TAU(H_TAU_ADD)
     &    BIND(C,NAME='edgedp_gpu_flush_tau')
          USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT_COMPLEX
          COMPLEX(C_FLOAT_COMPLEX) :: H_TAU_ADD(*)
        END FUNCTION EDGEDP_GPU_FLUSH_TAU
      END INTERFACE
      IF(.NOT.PF_ON) RETURN
      IF(PF_GPU_Q_READY) THEN
        ALLOCATE(TAU_ADD(PF_GPU_KM,PF_NROW,PF_GPU_NL))
        GSTAT=EDGEDP_GPU_FLUSH_TAU(TAU_ADD)
        IF(GSTAT.EQ.1_C_INT) THEN
          CALL PATHFAST_ADD_TAU(TAU,JE,PF_GPU_NL,PF_GPU_LIST,
     &                          PF_GPU_ATY,TAU_ADD)
        ENDIF
        DEALLOCATE(TAU_ADD)
        PF_GPU_Q_READY=.FALSE.
        PF_ON=.FALSE.
        RETURN
      ENDIF
      IF(PF_SP_READY) THEN
        IF(ALLOCATED(PF_SP_TAU_ADD)) THEN
          CALL PATHFAST_ADD_TAU(TAU,JE,PF_GPU_NL,PF_GPU_LIST,
     &                          PF_GPU_ATY,PF_SP_TAU_ADD)
          DEALLOCATE(PF_SP_TAU_ADD)
        ENDIF
        PF_SP_READY=.FALSE.
        PF_ON=.FALSE.
        RETURN
      ENDIF
      IF(.NOT.ALLOCATED(PF_Q)) THEN
        PF_GPU_LAZY_Q=.FALSE.
        PF_ON=.FALSE.
        RETURN
      ENDIF
      IF(PF_NO.EQ.1) THEN
        CALL PATHFAST_FLUSH1(TAU,JE)
      ELSE
        CALL PATHFAST_FLUSH_G(TAU,JE)
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_ADD_TAU(TAU,JE,NL_A,LIST_A,ATY_A,TAU_ADD)
C
      USE DIM_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE PATHFAST_MOD
      IMPLICIT NONE
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE,NL_A,LIST_A(NL_A),ATY_A(NL_A)
      COMPLEX TAU_ADD(PF_GPU_KM,PF_NROW,NL_A)
      INTEGER JB,JAT,KMAXJ,LF,ILF,MFS,IROW,INDF,INDJ
C
      DO JB=1,NL_A
        JAT=LIST_A(JB)
        KMAXJ=(LMAX(ATY_A(JB),JE)+1)**2
        DO LF=LF1,LF2,ISTEP_LF
          ILF=LF*LF+LF+1
          DO MFS=-LF,LF
            IROW=PF_ROWOFF(LF)+MFS+LF+1
            INDF=ILF+MFS
            DO INDJ=1,KMAXJ
              TAU(INDJ,INDF,JAT)=TAU(INDJ,INDF,JAT)+
     &                           TAU_ADD(INDJ,IROW,JB)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH_G(TAU,JE)
C
      USE DIM_MOD
      USE PATHFAST_MOD
      IMPLICIT NONE
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
C
      IF(.NOT.PF_ON) RETURN
      IF(.NOT.ALLOCATED(PF_Q)) THEN
        PF_ON=.FALSE.
        RETURN
      ENDIF
      IF(PF_NO.GT.1) CALL PATHFAST_FLUSH_CORE(TAU,JE,.FALSE.)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH_CORE(TAU,JE,IS_NO1)
C
      USE DIM_MOD
      USE APPROX_MOD, ONLY: ISPEED
      USE COOR_MOD, ONLY: N_PROT
      USE INIT_L_MOD, ONLY: LF1,LF2,ISTEP_LF
      USE TLDW_MOD, ONLY: TLT
      USE TRANS_MOD, ONLY: LMAX,TL
      USE PATHFAST_MOD
      USE OMP_LIB
      USE ISO_C_BINDING, ONLY: C_INT
      IMPLICIT NONE
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      INTEGER JE
      LOGICAL IS_NO1
C
      INTEGER NTF,JAT,KAT,NB,NB_K,N_ACTIVE,IP,JTYP,LMJ,LMJ_MAX,KM_MAX
      INTEGER NB_MAX,NU_FL,IU,LF,ILF,MFS,IROW,JT,LJ,B_K,IB0,NB_CUR
      INTEGER KMJ,IP0,INDJ,INDF,TMAX,ILJ,MJS
      LOGICAL USE_MFL,USE_CGEMM,HAVE_OB
      INTEGER(C_INT) :: PREV_OB
      DOUBLE PRECISION MFL_BYTES
      COMPLEX TLJ,ONEC,ZEROC,BETA
      INTEGER, ALLOCATABLE :: NB_JAT(:),OFF_JAT(:),KAT_LIST(:)
      INTEGER, ALLOCATABLE :: U_LIST(:),REP_KAT(:),REP_JAT(:)
      INTEGER, ALLOCATABLE :: INDF_ROW(:)
      COMPLEX, ALLOCATABLE :: TL_TAB(:,:),MFL(:,:,:)
      COMPLEX, ALLOCATABLE :: QS_BUF(:),MFL_BUF(:),TAU_J(:,:),TL_K(:)
      COMPLEX, ALLOCATABLE :: MFL_1(:,:),HLMIJ(:,:),EJ(:)
      REAL, ALLOCATABLE :: RLMIJ(:,:,:)
C
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      IF(PF_NROW.LE.0) THEN
        PF_ON=.FALSE.
        RETURN
      ENDIF
      NTF=MAX(1,OMP_GET_MAX_THREADS())
      TMAX=PF_NTHREADS-1
      ALLOCATE(NB_JAT(PF_NAT),OFF_JAT(PF_NAT+1))
C$OMP PARALLEL DO NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,KAT,NB) SCHEDULE(STATIC)
      DO JAT=1,PF_NAT
        NB=0
        DO KAT=1,PF_NAT
          IF(PF_USED(KAT,JAT)) NB=NB+1
        ENDDO
        NB_JAT(JAT)=NB
      ENDDO
C$OMP END PARALLEL DO
      OFF_JAT(1)=1
      DO JAT=1,PF_NAT
        OFF_JAT(JAT+1)=OFF_JAT(JAT)+NB_JAT(JAT)
      ENDDO
      N_ACTIVE=OFF_JAT(PF_NAT+1)-1
      IF(N_ACTIVE.LE.0) THEN
        DEALLOCATE(NB_JAT,OFF_JAT)
        PF_ON=.FALSE.
        RETURN
      ENDIF
      ALLOCATE(KAT_LIST(N_ACTIVE))
      LMJ_MAX=0
C$OMP PARALLEL DO NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,KAT,IP,JTYP,LMJ) REDUCTION(MAX:LMJ_MAX)
C$OMP& SCHEDULE(STATIC)
      DO JAT=1,PF_NAT
        IP=OFF_JAT(JAT)
        DO KAT=1,PF_NAT
          IF(PF_USED(KAT,JAT)) THEN
            KAT_LIST(IP)=KAT
            IP=IP+1
            JTYP=PF_JT(KAT,JAT)
            LMJ=LMAX(JTYP,JE)
            IF(LMJ.GT.LMJ_MAX) LMJ_MAX=LMJ
          ENDIF
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
      KM_MAX=(LMJ_MAX+1)**2
      NB_MAX=MAXVAL(NB_JAT)
      ALLOCATE(U_LIST(N_ACTIVE),REP_KAT(N_ACTIVE),REP_JAT(N_ACTIVE))
      CALL PF_DEDUP_BONDS(PF_NAT,N_ACTIVE,NB_JAT,OFF_JAT,KAT_LIST,JE,
     &                    NU_FL,U_LIST,REP_KAT,REP_JAT)
      ALLOCATE(INDF_ROW(PF_NROW),TL_TAB(0:LMJ_MAX,N_PROT))
      INDF_ROW=0
      DO LF=LF1,LF2,ISTEP_LF
        ILF=LF*LF+LF+1
        DO MFS=-LF,LF
          IROW=PF_ROWOFF(LF)+MFS+LF+1
          INDF_ROW(IROW)=ILF+MFS
        ENDDO
      ENDDO
      TL_TAB=ZEROC
      DO JT=1,N_PROT
        DO LJ=0,MIN(LMJ_MAX,LMAX(JT,JE))
          IF(ISPEED.EQ.1) THEN
            TL_TAB(LJ,JT)=TL(LJ,1,JT,JE)
          ELSE
            TL_TAB(LJ,JT)=TLT(LJ,1,JT,JE)
          ENDIF
        ENDDO
      ENDDO
      MFL_BYTES=8.D0*DBLE(PF_NLAM)*DBLE(KM_MAX)*DBLE(NU_FL)
      USE_MFL=(MFL_BYTES.LE.1.5D9)
      IF(USE_MFL) THEN
        ALLOCATE(MFL(PF_NLAM,KM_MAX,NU_FL))
C$OMP PARALLEL NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(IU,KAT,JAT,RLMIJ,HLMIJ,EJ)
        ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
        ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M))
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NU_FL
          KAT=REP_KAT(IU)
          JAT=REP_JAT(IU)
          CALL PF_BUILD_MFL1(KAT,JAT,JE,IS_NO1,PF_NLAM,KM_MAX,
     &                       RLMIJ,HLMIJ,EJ,MFL(1,1,IU))
        ENDDO
C$OMP END DO
        DEALLOCATE(RLMIJ,HLMIJ,EJ)
C$OMP END PARALLEL
      ENDIF
      CALL PF_ENSURE_OB_1(NTF,USE_CGEMM,PREV_OB,HAVE_OB)
      B_K=MIN(MAX(1,NB_MAX),256)
C$OMP PARALLEL NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,NB_K,IP0,JTYP,LMJ,KMJ,IB0,NB_CUR,BETA,LJ,ILJ)
C$OMP& PRIVATE(MJS,INDJ,IROW,INDF,TLJ,QS_BUF,MFL_BUF,TAU_J,TL_K)
C$OMP& PRIVATE(MFL_1,RLMIJ,HLMIJ,EJ)
      ALLOCATE(QS_BUF(PF_NROW*PF_NLAM*B_K))
      ALLOCATE(MFL_BUF(PF_NLAM*B_K*KM_MAX))
      ALLOCATE(TAU_J(PF_NROW,KM_MAX),TL_K(KM_MAX))
      IF(.NOT.USE_MFL) THEN
        ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
        ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M))
        ALLOCATE(MFL_1(PF_NLAM,KM_MAX))
      ENDIF
C$OMP DO SCHEDULE(DYNAMIC,1)
      DO JAT=1,PF_NAT
        NB_K=NB_JAT(JAT)
        IF(NB_K.LE.0) CYCLE
        IP0=OFF_JAT(JAT)
        JTYP=PF_JT(KAT_LIST(IP0),JAT)
        LMJ=LMAX(JTYP,JE)
        KMJ=(LMJ+1)**2
        DO LJ=0,LMJ
          ILJ=LJ*LJ+LJ+1
          TLJ=TL_TAB(LJ,JTYP)
          DO MJS=-LJ,LJ
            TL_K(ILJ+MJS)=TLJ
          ENDDO
        ENDDO
        DO IB0=1,NB_K,B_K
          NB_CUR=MIN(B_K,NB_K-IB0+1)
          IF(IB0.EQ.1) THEN
            BETA=ZEROC
          ELSE
            BETA=ONEC
          ENDIF
          IF(USE_MFL) THEN
            CALL PF_FLUSH_BLOCK(JAT,JE,IS_NO1,TMAX,NB_CUR,KMJ,KM_MAX,
     &           NU_FL,KAT_LIST(IP0+IB0-1),U_LIST(IP0+IB0-1),USE_MFL,
     &           USE_CGEMM,BETA,MFL,RLMIJ,HLMIJ,EJ,MFL_1,QS_BUF,
     &           MFL_BUF,TAU_J)
          ELSE
            CALL PF_FLUSH_BLOCK(JAT,JE,IS_NO1,TMAX,NB_CUR,KMJ,KM_MAX,
     &           1,KAT_LIST(IP0+IB0-1),U_LIST(IP0+IB0-1),USE_MFL,
     &           USE_CGEMM,BETA,MFL_1,RLMIJ,HLMIJ,EJ,MFL_1,QS_BUF,
     &           MFL_BUF,TAU_J)
          ENDIF
        ENDDO
        DO INDJ=1,KMJ
          TLJ=TL_K(INDJ)
          DO IROW=1,PF_NROW
            INDF=INDF_ROW(IROW)
            TAU(INDJ,INDF,JAT)=TAU(INDJ,INDF,JAT)+TLJ*TAU_J(IROW,INDJ)
          ENDDO
        ENDDO
      ENDDO
C$OMP END DO
      DEALLOCATE(QS_BUF,MFL_BUF,TAU_J,TL_K)
      IF(.NOT.USE_MFL) DEALLOCATE(RLMIJ,HLMIJ,EJ,MFL_1)
C$OMP END PARALLEL
      CALL PF_RESTORE_OB(PREV_OB,HAVE_OB)
      IF(ALLOCATED(MFL)) DEALLOCATE(MFL)
      DEALLOCATE(NB_JAT,OFF_JAT,KAT_LIST,U_LIST,REP_KAT,REP_JAT)
      DEALLOCATE(INDF_ROW,TL_TAB)
      PF_ON=.FALSE.
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PF_DEDUP_BONDS(NAT,N_ACTIVE,NB_JAT,OFF_JAT,KAT_LIST,
     &                          JE,NU_FL,U_LIST,REP_KAT,REP_JAT)
C
      USE COOR_MOD, ONLY: SYM_AT
      USE TRANS_MOD, ONLY: LMAX
      USE PATHFAST_MOD, ONLY: PF_JT
      IMPLICIT NONE
C
      INTEGER NAT,N_ACTIVE,NB_JAT(NAT),OFF_JAT(NAT+1)
      INTEGER KAT_LIST(N_ACTIVE),JE,NU_FL
      INTEGER U_LIST(N_ACTIVE),REP_KAT(N_ACTIVE),REP_JAT(N_ACTIVE)
C
      INTEGER, ALLOCATABLE :: HKEY(:,:),HVAL(:)
      INTEGER*8 TS,TSM1,H
      INTEGER JAT,IP,KAT,LMJ,KX,KY,KZ
      REAL XJ,YJ,ZJ
C
      TS=1_8
      DO WHILE(TS.LT.2_8*INT(N_ACTIVE,8))
        TS=TS*2_8
      ENDDO
      IF(TS.LT.16_8) TS=16_8
      TSM1=TS-1_8
      ALLOCATE(HKEY(4,0:TS-1),HVAL(0:TS-1))
      HVAL=0
      NU_FL=0
      DO JAT=1,NAT
        IF(NB_JAT(JAT).LE.0) CYCLE
        XJ=SYM_AT(1,JAT)
        YJ=SYM_AT(2,JAT)
        ZJ=SYM_AT(3,JAT)
        DO IP=OFF_JAT(JAT),OFF_JAT(JAT+1)-1
          KAT=KAT_LIST(IP)
          LMJ=LMAX(PF_JT(KAT,JAT),JE)
          KX=NINT((XJ-SYM_AT(1,KAT))*1.E4)
          KY=NINT((YJ-SYM_AT(2,KAT))*1.E4)
          KZ=NINT((ZJ-SYM_AT(3,KAT))*1.E4)
          H=IAND(INT(KX,8)*73856093_8+INT(KY,8)*19349663_8+
     &           INT(KZ,8)*83492791_8+INT(LMJ,8)*1000003_8,TSM1)
          DO
            IF(HVAL(H).EQ.0) THEN
              NU_FL=NU_FL+1
              HVAL(H)=NU_FL
              HKEY(1,H)=KX
              HKEY(2,H)=KY
              HKEY(3,H)=KZ
              HKEY(4,H)=LMJ
              REP_KAT(NU_FL)=KAT
              REP_JAT(NU_FL)=JAT
              U_LIST(IP)=NU_FL
              EXIT
            ELSEIF(HKEY(1,H).EQ.KX.AND.HKEY(2,H).EQ.KY.AND.
     &             HKEY(3,H).EQ.KZ.AND.HKEY(4,H).EQ.LMJ) THEN
              U_LIST(IP)=HVAL(H)
              EXIT
            ENDIF
            H=IAND(H+1_8,TSM1)
          ENDDO
        ENDDO
      ENDDO
      DEALLOCATE(HKEY,HVAL)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PF_BUILD_MFL1(KAT,JAT,JE,IS_NO1,NLAM_P,KM_U,
     &                         RLMIJ,HLMIJ,EJ,MFL_U)
C
      USE DIM_MOD, ONLY: NL_M,NO_ST_M
      USE APPROX_MOD, ONLY: ISPHER,NO
      USE EXPFAC_MOD, ONLY: EXPF
      USE LINLBD_MOD, ONLY: LBD
      USE TRANS_MOD, ONLY: LMAX
      USE PATHFAST_MOD, ONLY: PF_JT,PF_RHO,PF_TH,PF_PH
      IMPLICIT NONE
C
      INTEGER KAT,JAT,JE,NLAM_P,KM_U
      LOGICAL IS_NO1
      REAL RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M)
      COMPLEX MFL_U(NLAM_P,KM_U)
C
      INTEGER JTYP,LMJ,KMJ,MJ,LJ,ILJ,MUJM,MUJ,NUJMX,NUJ,MUJMX,MUJ2
      INTEGER LAMJ,MJS
      REAL THIJ,PHIIJ,PI,S2L1
      COMPLEX RHOIJ,EXP_J,ONEC,ZEROC,PREF
      DATA PI /3.141593/
C
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      JTYP=PF_JT(KAT,JAT)
      LMJ=LMAX(JTYP,JE)
      KMJ=(LMJ+1)**2
      RHOIJ=PF_RHO(KAT,JAT)
      THIJ=PF_TH(KAT,JAT)
      PHIIJ=PF_PH(KAT,JAT)
      EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
      EJ(0)=ONEC
      DO MJ=1,LMJ
        EJ(MJ)=EJ(MJ-1)*EXP_J
        EJ(-MJ)=CONJG(EJ(MJ))
      ENDDO
      CALL DJMN(-THIJ,RLMIJ,LMJ)
      CALL POLHAN(ISPHER,NO,LMJ,RHOIJ,HLMIJ)
      MFL_U(1:NLAM_P,1:KMJ)=ZEROC
      IF(IS_NO1) THEN
        DO LJ=0,LMJ
          ILJ=LJ*LJ+LJ+1
          S2L1=SQRT(FLOAT(LJ+LJ+1))
          MUJM=MIN(LJ,1)
          DO MUJ=-MUJM,MUJM
            PREF=HLMIJ(0,LJ)*(S2L1*EXPF(ABS(MUJ),LJ))
            DO MJS=-LJ,LJ
              MFL_U(MUJ+2,ILJ+MJS)=EJ(MJS)*PREF*RLMIJ(MUJ,MJS,LJ)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO LJ=0,LMJ
          ILJ=LJ*LJ+LJ+1
          S2L1=SQRT(FLOAT(LJ+LJ+1))
          NUJMX=MIN(LJ,NO/2)
          DO NUJ=0,NUJMX
            MUJMX=MIN(LJ,NO-NUJ-NUJ)
            DO MUJ2=-MUJMX,MUJMX
              LAMJ=LBD(MUJ2,NUJ)
              PREF=HLMIJ(NUJ,LJ)*(S2L1*EXPF(ABS(MUJ2),LJ))
              DO MJS=-LJ,LJ
                MFL_U(LAMJ,ILJ+MJS)=EJ(MJS)*PREF*RLMIJ(MUJ2,MJS,LJ)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PF_FLUSH_BLOCK(JAT,JE,IS_NO1,TMAX,NB_CUR,KMJ,KM_MAX,
     &           NU_FL,KAT_BLK,U_BLK,USE_MFL,USE_CGEMM,BETA,MFL,RLMIJ,
     &           HLMIJ,EJ,MFL_1,QS_K,MFL_K,TAU_J)
C
      USE DIM_MOD, ONLY: NL_M,NO_ST_M
      USE PATHFAST_MOD, ONLY: PF_NROW,PF_NLAM,PF_Q
      IMPLICIT NONE
C
      INTEGER JAT,JE,TMAX,NB_CUR,KMJ,KM_MAX,NU_FL
      INTEGER KAT_BLK(NB_CUR),U_BLK(NB_CUR)
      LOGICAL IS_NO1,USE_MFL,USE_CGEMM
      COMPLEX BETA
      COMPLEX MFL(PF_NLAM,KM_MAX,NU_FL)
      REAL RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M)
      COMPLEX MFL_1(PF_NLAM,KM_MAX)
      COMPLEX QS_K(PF_NROW,PF_NLAM,NB_CUR)
      COMPLEX MFL_K(PF_NLAM,NB_CUR,KMJ)
      COMPLEX TAU_J(PF_NROW,KM_MAX)
C
      INTEGER IB,KAT,IL,IL_OFF,IROW,IT,IU,K,KDIM
      COMPLEX ONEC,ZEROC,ACC
C
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      IF(IS_NO1) THEN
        IL_OFF=-2
      ELSE
        IL_OFF=0
      ENDIF
      DO IB=1,NB_CUR
        KAT=KAT_BLK(IB)
        DO IL=1,PF_NLAM
          DO IROW=1,PF_NROW
            QS_K(IROW,IL,IB)=PF_Q(IROW,IL+IL_OFF,KAT,JAT,0)
          ENDDO
          DO IT=1,TMAX
            DO IROW=1,PF_NROW
              QS_K(IROW,IL,IB)=QS_K(IROW,IL,IB)+
     &                         PF_Q(IROW,IL+IL_OFF,KAT,JAT,IT)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      IF(USE_MFL) THEN
        DO IB=1,NB_CUR
          IU=U_BLK(IB)
          DO K=1,KMJ
            DO IL=1,PF_NLAM
              MFL_K(IL,IB,K)=MFL(IL,K,IU)
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO IB=1,NB_CUR
          KAT=KAT_BLK(IB)
          CALL PF_BUILD_MFL1(KAT,JAT,JE,IS_NO1,PF_NLAM,KM_MAX,
     &                       RLMIJ,HLMIJ,EJ,MFL_1)
          DO K=1,KMJ
            DO IL=1,PF_NLAM
              MFL_K(IL,IB,K)=MFL_1(IL,K)
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      KDIM=PF_NLAM*NB_CUR
      IF(USE_CGEMM) THEN
        CALL CGEMM('N','N',PF_NROW,KMJ,KDIM,ONEC,QS_K,PF_NROW,MFL_K,
     &             KDIM,BETA,TAU_J,PF_NROW)
      ELSE
        IF(BETA.EQ.ZEROC) TAU_J(1:PF_NROW,1:KMJ)=ZEROC
        DO K=1,KMJ
          DO IB=1,NB_CUR
            DO IL=1,PF_NLAM
              ACC=MFL_K(IL,IB,K)
              DO IROW=1,PF_NROW
                TAU_J(IROW,K)=TAU_J(IROW,K)+QS_K(IROW,IL,IB)*ACC
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PF_ENSURE_OB_1(NTF,USE_CGEMM,PREV_OB,HAVE_OB)
C
      USE ISO_C_BINDING, ONLY: C_PTR,C_FUNPTR,C_CHAR,C_INT,C_NULL_PTR,
     &                         C_NULL_CHAR,C_ASSOCIATED,C_F_PROCPOINTER
      IMPLICIT NONE
C
      INTEGER NTF
      LOGICAL USE_CGEMM,HAVE_OB
      INTEGER(C_INT) :: PREV_OB
C
      INTERFACE
        TYPE(C_FUNPTR) FUNCTION PF_DLSYM(HANDLE,NAME)
     &    BIND(C,NAME='dlsym')
          USE ISO_C_BINDING, ONLY: C_PTR,C_FUNPTR,C_CHAR
          TYPE(C_PTR), VALUE :: HANDLE
          CHARACTER(KIND=C_CHAR), DIMENSION(*) :: NAME
        END FUNCTION PF_DLSYM
      END INTERFACE
      ABSTRACT INTERFACE
        SUBROUTINE PF_OB_SET(NT) BIND(C)
          USE ISO_C_BINDING, ONLY: C_INT
          INTEGER(C_INT), VALUE :: NT
        END SUBROUTINE PF_OB_SET
        INTEGER(C_INT) FUNCTION PF_OB_GET() BIND(C)
          USE ISO_C_BINDING, ONLY: C_INT
        END FUNCTION PF_OB_GET
      END INTERFACE
C
      TYPE(C_FUNPTR) :: FP_SET,FP_GET
      PROCEDURE(PF_OB_SET), POINTER :: SET_OB
      PROCEDURE(PF_OB_GET), POINTER :: GET_OB
      CHARACTER*8 ENV
      INTEGER ELEN,ESTAT
C
      USE_CGEMM=.TRUE.
      HAVE_OB=.FALSE.
      PREV_OB=1_C_INT
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_BLAS',ENV,ELEN,ESTAT)
      IF(ESTAT.EQ.0.AND.ELEN.GE.1) THEN
        IF(ENV(1:1).EQ.'0') THEN
          USE_CGEMM=.FALSE.
          RETURN
        ENDIF
      ENDIF
      FP_SET=PF_DLSYM(C_NULL_PTR,
     &                'openblas_set_num_threads'//C_NULL_CHAR)
      IF(C_ASSOCIATED(FP_SET)) THEN
        CALL C_F_PROCPOINTER(FP_SET,SET_OB)
        FP_GET=PF_DLSYM(C_NULL_PTR,
     &                  'openblas_get_num_threads'//C_NULL_CHAR)
        IF(C_ASSOCIATED(FP_GET)) THEN
          CALL C_F_PROCPOINTER(FP_GET,GET_OB)
          PREV_OB=GET_OB()
          HAVE_OB=.TRUE.
          IF(PREV_OB.NE.1_C_INT) CALL SET_OB(1_C_INT)
        ELSE
          CALL SET_OB(1_C_INT)
        ENDIF
      ELSE
        IF(NTF.GT.1) THEN
          USE_CGEMM=.FALSE.
          CALL GET_ENVIRONMENT_VARIABLE('OPENBLAS_NUM_THREADS',
     &                                  ENV,ELEN,ESTAT)
          IF(ESTAT.EQ.0.AND.ELEN.GE.1) THEN
            IF(ENV(1:ELEN).EQ.'1') USE_CGEMM=.TRUE.
          ENDIF
        ENDIF
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PF_RESTORE_OB(PREV_OB,HAVE_OB)
C
      USE ISO_C_BINDING, ONLY: C_PTR,C_FUNPTR,C_CHAR,C_INT,C_NULL_PTR,
     &                         C_NULL_CHAR,C_ASSOCIATED,C_F_PROCPOINTER
      IMPLICIT NONE
C
      INTEGER(C_INT) :: PREV_OB
      LOGICAL HAVE_OB
C
      INTERFACE
        TYPE(C_FUNPTR) FUNCTION PF_DLSYM(HANDLE,NAME)
     &    BIND(C,NAME='dlsym')
          USE ISO_C_BINDING, ONLY: C_PTR,C_FUNPTR,C_CHAR
          TYPE(C_PTR), VALUE :: HANDLE
          CHARACTER(KIND=C_CHAR), DIMENSION(*) :: NAME
        END FUNCTION PF_DLSYM
      END INTERFACE
      ABSTRACT INTERFACE
        SUBROUTINE PF_OB_SET(NT) BIND(C)
          USE ISO_C_BINDING, ONLY: C_INT
          INTEGER(C_INT), VALUE :: NT
        END SUBROUTINE PF_OB_SET
      END INTERFACE
C
      TYPE(C_FUNPTR) :: FP_SET
      PROCEDURE(PF_OB_SET), POINTER :: SET_OB
C
      IF(.NOT.HAVE_OB) RETURN
      IF(PREV_OB.EQ.1_C_INT) RETURN
      FP_SET=PF_DLSYM(C_NULL_PTR,
     &                'openblas_set_num_threads'//C_NULL_CHAR)
      IF(C_ASSOCIATED(FP_SET)) THEN
        CALL C_F_PROCPOINTER(FP_SET,SET_OB)
        CALL SET_OB(PREV_OB)
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE DJMN1(RBETA,R,LMAX)
C
C  Same as DJMN but only the elements R(M2,M1,L) with |M1|,|M2| <= 1 are
C  produced (all that MATDIF reads when the Rehr-Albers order is 1).
C  Messiah convention, stored as R(M2,M1,L). The L=1 block is the one
C  of DJMN, higher L follow from the three-term recurrence in L.
C
      USE DIM_MOD
C
      DIMENSION R(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      DIMENSION DPREV(-1:1,-1:1),DCUR(-1:1,-1:1),DNEXT(-1:1,-1:1)
C
      DATA SMALL,SQR2 /0.001,1.4142136/
C
      C=COS(RBETA)*0.5
      S=SIN(RBETA)*0.5
      IF(ABS(S).LT.SMALL) THEN
        CALL DJMN(RBETA,R,LMAX)
        RETURN
      ENDIF
      CB=C+C
      S1=S*SQR2
      C1=0.5+C
      R(0,0,0)=1.0
      IF(LMAX.EQ.0) RETURN
      R(-1,-1,1)=C1
      R(0,-1,1)=S1
      R(1,-1,1)=1.-C1
      R(-1,0,1)=-S1
      R(0,0,1)=CB
      R(1,0,1)=S1
      R(-1,1,1)=1.-C1
      R(0,1,1)=-S1
      R(1,1,1)=C1
      IF(LMAX.EQ.1) RETURN
      DO M1=-1,1
        DO M2=-1,1
          DPREV(M2,M1)=0.
          DCUR(M2,M1)=R(M2,M1,1)
        ENDDO
      ENDDO
      DPREV(0,0)=1.
      DO L=1,LMAX-1
        XJ=FLOAT(L)
        XL1=XJ+1.
        DO M1=-1,1
          DO M2=-1,1
            XM2=FLOAT(M2)
            XM1=FLOAT(M1)
            A1=XL1*(2.*XJ+1.)/SQRT((XL1*XL1-XM2*XM2)*(XL1*XL1-XM1*XM1))
            A2=CB-XM2*XM1/(XJ*XL1)
            A3=SQRT((XJ*XJ-XM2*XM2)*(XJ*XJ-XM1*XM1))/(XJ*(2.*XJ+1.))
            DNEXT(M2,M1)=A1*(A2*DCUR(M2,M1)-A3*DPREV(M2,M1))
          ENDDO
        ENDDO
        DO M1=-1,1
          DO M2=-1,1
            R(M2,M1,L+1)=DNEXT(M2,M1)
            DPREV(M2,M1)=DCUR(M2,M1)
            DCUR(M2,M1)=DNEXT(M2,M1)
          ENDDO
        ENDDO
      ENDDO
C
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE PATHFAST_FLUSH_ORD(SBUF,KORD,JE)
C
C  Flush single-order edge buffer SBUF(:,:,KAT,JAT) into
C  PF_TAU_ORD(:,:,JAT,KORD) using the general LBD(MUJ2,NUJ) layout.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE ROT_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE DJCACHE_MOD
      USE OMP_LIB
C
      INTEGER KORD,JE
      COMPLEX SBUF(PF_NROW,PF_NLAM,PF_NAT,PF_NAT)
      INTEGER NTF,JAT,KAT,JTYP,LMJ,LF,ILF,MFS,IROW,INDF,LJ,ILJ
      INTEGER NUJMX,MJS,NUJ,MUJMX,MUJ2,LAMJ
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: HLMIJ
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: RLMIJ
      COMPLEX RHOIJ,EXP_J,EJ(-NL_M:NL_M),TLJ,SUMQ,SUMN,ONEC
      REAL THIJ,PHIIJ,PI
      DATA PI /3.141593/
C
      IF(.NOT.PF_ORD_ON) RETURN
      IF((KORD.LT.2).OR.(KORD.GT.PF_ORD_MAX)) RETURN
      ONEC=(1.,0.)
      NTF=OMP_GET_MAX_THREADS()
      IF(DJCACHE_ON.EQ.1) THEN
        IF(ALLOCATED(DJCACHE_HIT)) NTF=MIN(NTF,SIZE(DJCACHE_HIT))
      ENDIF
C$OMP PARALLEL NUM_THREADS(NTF) DEFAULT(SHARED)
C$OMP& PRIVATE(JAT,KAT,JTYP,LMJ,RHOIJ,THIJ,PHIIJ,EXP_J,EJ,MUJ2)
C$OMP& PRIVATE(RLMIJ,HLMIJ,LAMJ,IROW,LF,ILF,MFS,INDF,LJ,ILJ,TLJ)
C$OMP& PRIVATE(NUJMX,MJS,SUMQ,NUJ,MUJMX,SUMN)
      ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
      ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1))
C$OMP DO SCHEDULE(DYNAMIC)
      DO JAT=1,PF_NAT
        DO KAT=1,PF_NAT
          IF(.NOT.PF_USED(KAT,JAT)) CYCLE
          IF(ALL(SBUF(:,:,KAT,JAT).EQ.(0.,0.))) CYCLE
          JTYP=PF_JT(KAT,JAT)
          LMJ=LMAX(JTYP,JE)
          RHOIJ=PF_RHO(KAT,JAT)
          THIJ=PF_TH(KAT,JAT)
          PHIIJ=PF_PH(KAT,JAT)
          EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
          EJ(0)=ONEC
          DO MJS=1,LMJ
            EJ(MJS)=EJ(MJS-1)*EXP_J
            EJ(-MJS)=CONJG(EJ(MJS))
          ENDDO
          CALL DJMN2(-THIJ,RLMIJ,LMJ,1)
          CALL POLHAN(ISPHER,NO,LMJ,RHOIJ,HLMIJ)
          DO LF=LF1,LF2,ISTEP_LF
            ILF=LF*LF+LF+1
            DO MFS=-LF,LF
              IROW=PF_ROWOFF(LF)+MFS+LF+1
              INDF=ILF+MFS
              DO LJ=0,LMJ
                ILJ=LJ*LJ+LJ+1
                IF(ISPEED.EQ.1) THEN
                  TLJ=TL(LJ,1,JTYP,JE)
                ELSE
                  TLJ=TLT(LJ,1,JTYP,JE)
                ENDIF
                NUJMX=MIN(LJ,NO/2)
                DO MJS=-LJ,LJ
                  SUMQ=(0.,0.)
                  DO NUJ=0,NUJMX
                    MUJMX=MIN(LJ,NO-NUJ-NUJ)
                    SUMN=(0.,0.)
                    DO MUJ2=-MUJMX,MUJMX
                      LAMJ=LBD(MUJ2,NUJ)
                      SUMN=SUMN+SBUF(IROW,LAMJ,KAT,JAT)*
     &RLMIJ(MUJ2,MJS,LJ)
                    ENDDO
                    SUMQ=SUMQ+SUMN*HLMIJ(NUJ,LJ)
                  ENDDO
                  PF_TAU_ORD(ILJ+MJS,INDF,JAT,KORD)=
     &PF_TAU_ORD(ILJ+MJS,INDF,JAT,KORD)+TLJ*EJ(MJS)*SUMQ
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C$OMP END DO
      DEALLOCATE(RLMIJ,HLMIJ)
C$OMP END PARALLEL
      RETURN
      END
