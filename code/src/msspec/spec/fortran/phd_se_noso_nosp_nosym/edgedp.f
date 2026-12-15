C
C=======================================================================
C
C  EDGEDP : edge-state dynamic programming for the grouped path sum
C           (PROTOTYPE, 2026-11-20, off unless MSSPEC_EDGEDP=1).
C
C  The path rule of FINDPATHS is: first atom /= emitter, and every next
C  atom /= the current atom (returns i->j->i and to the emitter ARE
C  allowed).  The scattering matrix of a step depends on the TRIPLE
C  (previous atom, current atom, next atom) only, so a state made of the
C  last EDGE (previous atom, current atom) carries all the memory the
C  rest of the path needs.  PATHACC accumulates
C       Q(row,MUJ,KAT,JAT) = sum over paths ending with edge (KAT,JAT) of
C                            COEF * (F_(M-1) ... F_1 R1)(MUJ)
C  and this routine obtains the same Q by the recurrence
C       S_(k+1)(j,l) = sum_i  Fp(i,j,l) * S_k(i,j)       (l /= j)
C  with Fp = F * exp(i rho_jl)/R_jl * DW(i,j,l).  Cost per order is
C  N**3 small products instead of N**order paths.
C  PATHFAST_FLUSH is not changed.  First-order paths still use PATHOP.
C
C  Rehr-Albers orders NO=2,3 (2026-11): EDGEDP_RUN_G / EDGEDP_FPJ_G at the
C  end of this file (lambda=(mu,nu) basis, NLAM=6,10); NO=1 uses
C  EDGEDP_RUN / EDGEDP_FPJ unchanged.
C
C  Used only when PF_ON and IPW=0, ILENGTH=0, I_NO=0 and NDIF >= 2
C  (no filter that depends on the whole path).
C
C  Forward/backward-scattering filter (IFWD=1).  FINDPATHS counts, along
C  a path, the scatterers a_k (k=1..m-1, i.e. every atom that has both an
C  incoming and an outgoing bond; NOT the emitter, NOT the last atom)
C  whose angle between incoming and outgoing bond is outside the cones:
C    IBWD(type)=0 : count if cos < cos(RTHFWD)
C    IBWD(type)=1 : count if (cos > cos(RTHBWD) and cos < -SMALL) or
C                            (cos < cos(RTHFWD) and cos >= 0)
C  with type = type of the scatterer a_k, SMALL=1e-4, and prunes the path
C  when the count exceeds NTHOUT.  The count is a sum of triple-local
C  0/1 terms, so the DP state is (edge i->j, count c), c=0..CM with
C  CM=min(NTHOUT,NDIF-1):  S(j->l,c+off(i,j,l)) += Fp(i,j,l) S(i->j,c),
C  dropped if c+off > CM.  First edges (emitter->a_1) start at c=0.
C  The result added to PF_Q is the sum over c.  IFWD=0 gives CM=0, off=0.
C
C  Lazy order 2 (2026-11-30): for NDIF=2 only the triples (emitter,j,l)
C  are needed, since S_1 is zero outside the edges leaving the emitter.
C  They are built per middle atom j in the slab loop (N**2 triples, no
C  N**3 table).  MSSPEC_EDGEDP_LAZY2=0 switches it off.
C
C  Table cache (2026-11-30): see EDGEDP_CACHE_MOD.
C
C=======================================================================
C
      MODULE EDGEDP_CACHE_MOD
C  The triple table Fp(i,j,l) depends on the cluster, the energy and the
C  t-matrices, not on the emitter and not on the detector direction.  It
C  is kept between calls of EDGEDP_RUN / EDGEDP_RUN_G in one process and
C  reused when every input it was built from is exactly equal.
C  MSSPEC_EDGEDP_CACHE=0 switches the cache off.
        IMPLICIT NONE
        LOGICAL :: EC_VALID = .FALSE.
        INTEGER :: EC_NA=0,EC_NL=0,EC_NLAM=0,EC_JE=0,EC_LF2=0
        INTEGER :: EC_IFWD=0,EC_NPROT=0,EC_ISPH=0
        COMPLEX :: EC_VK=(0.,0.)
        REAL :: EC_VK2=0.,EC_ZSURF=0.,EC_RSJ=0.
        INTEGER, ALLOCATABLE :: EC_LIST(:),EC_ATY(:),EC_LMX(:),EC_IBW(:)
        REAL, ALLOCATABLE :: EC_POS(:,:),EC_UJ2(:),EC_CF(:),EC_CB(:)
        COMPLEX, ALLOCATABLE :: EC_TL(:,:)
        COMPLEX, ALLOCATABLE :: EC_FP(:,:,:,:,:)
        INTEGER*1, ALLOCATABLE :: EC_OFF(:,:,:)
      CONTAINS
C
        LOGICAL FUNCTION EC_MATCH(NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT,
     &LIST,ATY,IBW,ZSURF,COSF,COSB)
          USE COOR_MOD
          USE TRANS_MOD
          USE DEBWAL_MOD
          INTEGER NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT
          INTEGER LIST(NA),ATY(NA),IBW(NPROT)
          REAL ZSURF,COSF(NPROT),COSB(NPROT)
          INTEGER K,KT,LL
          EC_MATCH=.FALSE.
          IF(.NOT.EC_VALID) RETURN
          IF(.NOT.ALLOCATED(EC_FP)) RETURN
          IF(EC_NA.NE.NA.OR.EC_NL.NE.NL.OR.EC_NLAM.NE.NLAM) RETURN
          IF(EC_JE.NE.JE.OR.EC_LF2.NE.LF2.OR.EC_IFWD.NE.IFWD) RETURN
          IF(EC_ISPH.NE.ISPH.OR.EC_NPROT.NE.NPROT) RETURN
          IF(EC_VK.NE.VK(JE).OR.EC_VK2.NE.VK2(JE)) RETURN
          IF(EC_ZSURF.NE.ZSURF.OR.EC_RSJ.NE.RSJ) RETURN
          DO K=1,NL
            IF(EC_LIST(K).NE.LIST(K)) RETURN
          ENDDO
          DO K=1,NA
            IF(EC_ATY(K).NE.ATY(K)) RETURN
          ENDDO
          DO K=1,NL
            DO KT=1,3
              IF(EC_POS(KT,K).NE.SYM_AT(KT,LIST(K))) RETURN
            ENDDO
          ENDDO
          DO KT=1,NPROT
            IF(EC_LMX(KT).NE.LMAX(KT,JE)) RETURN
            IF(EC_IBW(KT).NE.IBW(KT)) RETURN
            IF(EC_UJ2(KT).NE.UJ2(KT)) RETURN
            IF(EC_CF(KT).NE.COSF(KT).OR.EC_CB(KT).NE.COSB(KT)) RETURN
            DO LL=0,LMAX(KT,JE)
              IF(EC_TL(LL,KT).NE.TL(LL,1,KT,JE)) RETURN
            ENDDO
          ENDDO
          EC_MATCH=.TRUE.
        END FUNCTION EC_MATCH
C
        SUBROUTINE EC_STORE(NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT,
     &LIST,ATY,IBW,ZSURF,COSF,COSB)
C  Record the key of the table now held in EC_FP / EC_OFF.
          USE COOR_MOD
          USE TRANS_MOD
          USE DEBWAL_MOD
          INTEGER NA,NL,NLAM,JE,LF2,IFWD,ISPH,NPROT
          INTEGER LIST(NA),ATY(NA),IBW(NPROT)
          REAL ZSURF,COSF(NPROT),COSB(NPROT)
          INTEGER K,KT,LL,LMX
          IF(ALLOCATED(EC_LIST)) DEALLOCATE(EC_LIST,EC_ATY,EC_LMX,
     &EC_IBW,EC_POS,EC_UJ2,EC_CF,EC_CB,EC_TL)
          LMX=0
          DO KT=1,NPROT
            LMX=MAX(LMX,LMAX(KT,JE))
          ENDDO
          ALLOCATE(EC_LIST(NA),EC_ATY(NA),EC_LMX(NPROT),EC_IBW(NPROT))
          ALLOCATE(EC_POS(3,NL),EC_UJ2(NPROT),EC_CF(NPROT),EC_CB(NPROT))
          ALLOCATE(EC_TL(0:LMX,NPROT))
          EC_NA=NA
          EC_NL=NL
          EC_NLAM=NLAM
          EC_JE=JE
          EC_LF2=LF2
          EC_IFWD=IFWD
          EC_ISPH=ISPH
          EC_NPROT=NPROT
          EC_VK=VK(JE)
          EC_VK2=VK2(JE)
          EC_ZSURF=ZSURF
          EC_RSJ=RSJ
          EC_LIST=LIST
          EC_ATY=ATY
          DO K=1,NL
            DO KT=1,3
              EC_POS(KT,K)=SYM_AT(KT,LIST(K))
            ENDDO
          ENDDO
          EC_TL=(0.,0.)
          DO KT=1,NPROT
            EC_LMX(KT)=LMAX(KT,JE)
            EC_IBW(KT)=IBW(KT)
            EC_UJ2(KT)=UJ2(KT)
            EC_CF(KT)=COSF(KT)
            EC_CB(KT)=COSB(KT)
            DO LL=0,LMAX(KT,JE)
              EC_TL(LL,KT)=TL(LL,1,KT,JE)
            ENDDO
          ENDDO
          EC_VALID=.TRUE.
        END SUBROUTINE EC_STORE
C
        SUBROUTINE EC_DROP()
          IF(ALLOCATED(EC_FP)) DEALLOCATE(EC_FP)
          IF(ALLOCATED(EC_OFF)) DEALLOCATE(EC_OFF)
          EC_VALID=.FALSE.
        END SUBROUTINE EC_DROP
C
        SUBROUTINE EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
C  Read MSSPEC_EDGEDP_LAZY2 and MSSPEC_EDGEDP_CACHE (default on, '0'
C  switches off).  The cache needs ISPEED=1 and IDCM=0: otherwise the
C  table build writes global Debye-Waller arrays that a hit would skip.
          INTEGER NDIF,ISPEED,IDCM
          LOGICAL LAZY2,USEC
          CHARACTER*8 S
          INTEGER SL,SS
          LAZY2=NDIF.EQ.2
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_LAZY2',S,SL,SS)
          IF(SS.EQ.0.AND.SL.GE.1) THEN
            IF(S(1:1).EQ.'0') LAZY2=.FALSE.
          ENDIF
          USEC=(ISPEED.EQ.1).AND.(IDCM.EQ.0)
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_CACHE',S,SL,SS)
          IF(SS.EQ.0.AND.SL.GE.1) THEN
            IF(S(1:1).EQ.'0') USEC=.FALSE.
          ENDIF
        END SUBROUTINE EC_SWITCHES
      END MODULE EDGEDP_CACHE_MOD
C
C=======================================================================
C
      SUBROUTINE EDGEDP_CHECK(ND0,OK)
C
      USE APPROX_MOD
      USE RA_MOD
      USE PATHFAST_MOD
C
      INTEGER ND0
      LOGICAL OK
      CHARACTER*8 SETTING
      INTEGER SLEN,SSTAT
C
      OK=.FALSE.
      PF_EDGEDP=.FALSE.
      SETTING='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP',SETTING,SLEN,SSTAT)
      IF(.NOT.(SSTAT.EQ.0.AND.SLEN.GT.0.AND.SETTING(1:1).EQ.'1')) THEN
        PRINT '(A)','EDGEDP: OFF (MSSPEC_EDGEDP not 1)'
        RETURN
      ENDIF
      IF(.NOT.PF_ON) THEN
        PRINT '(A)','EDGEDP: OFF (PATHFAST regrouping is off)'
        RETURN
      ENDIF
C  RA48 2026-11-30: gate raised from NO<=3 to NO<=8 (EDGEDP_RUN_G is
C  general in NLAM=(NO+1)(NO+2)/2).
      IF((PF_NO.LT.1).OR.(PF_NO.GT.8)) THEN
        PRINT '(A,I3,A)','EDGEDP: OFF (RA order NO =',PF_NO,
     &' not in 1..8)'
        RETURN
      ENDIF
      IF(ND0.NE.0) THEN
        PRINT '(A)','EDGEDP: OFF (ND0 /= 0)'
        RETURN
      ENDIF
      IF((IPW.NE.0).OR.(ILENGTH.NE.0)) THEN
        PRINT '(A)','EDGEDP: OFF (path filter active)'
        RETURN
      ENDIF
      IF(I_NO.NE.0) THEN
        PRINT '(A)','EDGEDP: OFF (I_NO /= 0)'
        RETURN
      ENDIF
      IF(NDIF.LT.2) THEN
        PRINT '(A)','EDGEDP: OFF (NDIF < 2)'
        RETURN
      ENDIF
      OK=.TRUE.
      PRINT '(A,I2)','EDGEDP: checks passed, RA order NO =',PF_NO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_RUN(IATL,JE,ZSURF,NTOMP)
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      USE EDGEDP_CACHE_MOD
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL LAZY2,USEC,HIT
      INTEGER IONLY
C
      INTEGER NA,NL,KTYP,KNUM,KATL,I,J,L,K,IA,IB,IR,IM,MU1,MU,MUI,MUO
      INTEGER LF,MFS,IROW,MU1MAX,NN,KORD,JTYPJ,KTYPL,LAMI,LAMO,NR,JTYPL
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: SOLD,SNEW
      LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: REACH,RNEW
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: CNT,CNEW
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFT
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:) :: OFFJ
      REAL, ALLOCATABLE, DIMENSION(:) :: COSF,COSB
      INTEGER CM,C,CN,OF,EDGEDP_OFF,KT
      COMPLEX TSUM
      LOGICAL ANYR
      DOUBLE PRECISION TOT,EXPCT,DNL
      DOUBLE PRECISION BYTES
      LOGICAL STREAM
      LOGICAL FDONE
      CHARACTER*8 STRENV
      INTEGER STRLEN,STRSTAT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: FPJ
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
C  Slab cache for streaming mode (STREAMFIX 2026-11-21)
      DOUBLE PRECISION BUDG,SLB,EDGEDP_BUDGET
      INTEGER NKEEP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPC
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFC
C
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,CEXL,RHO01L
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,RHOJK,COMPL1
      REAL R1X,R1Y,R1Z,CT,THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,TH01L,PHI01L
      REAL SMALL
      COMPLEX FSC
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: R1A
C
      DATA SMALL /0.0001/
C
C  NO=2,3: separate code path (EDGEDP_RUN_G); this routine is NO=1 only.
C
C  Factorised recursion (MSSPEC_EDGEDP_FACT=1), no triple table
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_FACT',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') THEN
          CALL EDGEDP_RUN_F(IATL,JE,ZSURF,NTOMP,FDONE)
          IF(FDONE) RETURN
        ENDIF
      ENDIF
      IF(PF_GPU_LAZY_Q) CALL PATHFAST_ENSURE_Q()
      IF(I_REN.GE.1) THEN
        PF_EDGEDP=.FALSE.
        RETURN
      ENDIF
      IF(PF_NO.GT.1) THEN
        CALL EDGEDP_RUN_G(IATL,JE,ZSURF,NTOMP)
        RETURN
      ENDIF
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NA=PF_NAT
      NR=PF_NROW
      PF_EDGEDP=.FALSE.
      CALL SYSTEM_CLOCK(TC0,TCR)
C
C  Atom list (global atom indices, with their types)
C
      ALLOCATE(LIST(NA),ATY(NA))
      CM=0
      IF(IFWD.EQ.1) CM=MAX(0,MIN(NTHOUT,NDIF-1))
      ALLOCATE(COSF(N_PROT),COSB(N_PROT))
      COSF=1.
      COSB=-1.
      IF(IFWD.EQ.1) THEN
        DO KT=1,N_PROT
          COSF(KT)=COS(RTHFWD(KT))
          IF(IBWD(KT).EQ.1) COSB(KT)=COS(RTHBWD(KT))
        ENDDO
        PRINT '(A,I3)','EDGEDP: forward filter, off-cone limit CM =',CM
      ENDIF
      ATY=0
      NL=0
      DO KTYP=1,N_PROT
        DO KNUM=1,NATYP(KTYP)
          KATL=NCORR(KNUM,KTYP)
          IF(KATL.GE.1.AND.KATL.LE.NA) THEN
            NL=NL+1
            LIST(NL)=KATL
            ATY(KATL)=KTYP
          ENDIF
        ENDDO
      ENDDO
      BUDG=EDGEDP_BUDGET()
      BYTES=73.D0*DBLE(NA)**3
      STREAM=BYTES.GT.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STREAM=.TRUE.
      ENDIF
C  Lazy order 2 and table cache (header comment)
      CALL EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
      HIT=.FALSE.
      IF(USEC) HIT=EC_MATCH(NA,NL,3,JE,LF2,IFWD,ISPHER,N_PROT,LIST,ATY,
     &IBWD,ZSURF,COSF,COSB)
      IF(.NOT.HIT) CALL EC_DROP()
      IF(HIT) THEN
        STREAM=.FALSE.
        LAZY2=.FALSE.
        PRINT '(A)','EDGEDP: table cache HIT (triple table reused)'
      ELSE
        IF(USEC) PRINT '(A)','EDGEDP: table cache MISS'
        IF(LAZY2) THEN
          STREAM=.TRUE.
          PRINT '(A)','EDGEDP: lazy order 2, triples (emitter,j,l) only'
        ENDIF
      ENDIF
      IONLY=0
      IF(LAZY2) IONLY=IATL
      NKEEP=0
      IF(STREAM) THEN
        BYTES=16.D0*DBLE(NR)*3.D0*DBLE(NA)**2*DBLE(CM+1)+73.D0*
     &DBLE(NA)**2*DBLE(NTOMP)
        IF(BYTES.GT.2.D0*BUDG) THEN
          PRINT '(A,F8.1,A)','EDGEDP: OFF (state arrays would need ',
     &BYTES/1.D6,' MB)'
          DEALLOCATE(LIST,ATY,COSF,COSB)
          RETURN
        ENDIF
C  Keep as many j-slabs as fit in the budget left after the state
        SLB=73.D0*DBLE(NA)**2
        NKEEP=INT(MAX(0.D0,BUDG-BYTES)/SLB)
        NKEEP=MIN(NKEEP,NL)
        IF(LAZY2) NKEEP=0
        PRINT '(A,I5,A,I5,A,F8.2,A)','EDGEDP: streaming mode, slabs '
     &//'cached ',NKEEP,' of ',NL,' (budget ',BUDG/1.D9,' GB)'
      ENDIF
C
C  Segment geometry for every ordered pair
C
      ALLOCATE(SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA))
      ALLOCATE(STH(NA,NA),SPH(NA,NA),SRHO(NA,NA))
      SX=0.
      SY=0.
      SZ=0.
      SR=1.
      STH=0.
      SPH=0.
      SRHO=ZEROC
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IB,J,IA,I,CTROIS1,COMPL1,PHIJK) SCHEDULE(STATIC)
      DO IB=1,NL
        J=LIST(IB)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            SX(I,J)=SYM_AT(1,J)-SYM_AT(1,I)
            SY(I,J)=SYM_AT(2,J)-SYM_AT(2,I)
            SZ(I,J)=SYM_AT(3,J)-SYM_AT(3,I)
            SR(I,J)=SQRT(SX(I,J)*SX(I,J)+SY(I,J)*SY(I,J)+SZ(I,J)*SZ(I,J))
            SRHO(I,J)=VK(JE)*SR(I,J)
            CTROIS1=SZ(I,J)/SR(I,J)
            IF(CTROIS1.GT.1.) THEN
              CTROIS1=1.
            ELSEIF(CTROIS1.LT.-1.) THEN
              CTROIS1=-1.
            ENDIF
            STH(I,J)=ACOS(CTROIS1)
            COMPL1=SX(I,J)+IC*SY(I,J)
            CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
            SPH(I,J)=PHIJK
          ENDIF
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
      CALL SYSTEM_CLOCK(TC1)
C
C  Triple table Fp(MUo,MUi ; l ; i ; j)  (scalar factors included)
C
      IF(HIT) THEN
        CALL MOVE_ALLOC(EC_FP,FP)
        CALL MOVE_ALLOC(EC_OFF,OFFT)
      ENDIF
      IF(.NOT.STREAM.AND..NOT.HIT) THEN
      ALLOCATE(FP(3,3,NA,NA,NA),OFFT(NA,NA,NA))
      FP=ZEROC
      OFFT=0
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,JTYPJ,IA,I,IB,L,KTYPL,THIJ,PHIIJ,THJK,PHIJK,RHOIJ,
C$OMP& RHOJK,CTROIS1,COSTHIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,AIJK,BIJK,
C$OMP& CIJK,FSC,MUI,LAMI,MUO,LAMO)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
C$OMP DO SCHEDULE(DYNAMIC)
      DO KATL=1,NL
        J=LIST(KATL)
        JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFT(L,I,J)=EDGEDP_OFF(COSTHIJK,
     &COSF(JTYPJ),COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO MUI=-1,1
                  LAMI=LBD(MUI,0)
                  DO MUO=-1,1
                    LAMO=LBD(MUO,0)
                    FP(MUO+2,MUI+2,L,I,J)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDDO
C$OMP END DO
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
C
C  First state S_1(IATL,a1) = CEX(1)/k * R1(row,MU1)
C
      ALLOCATE(SOLD(NR,3,NA,NA,0:CM),SNEW(NR,3,NA,NA,0:CM))
      ALLOCATE(REACH(NA,NA,0:CM),RNEW(NA,NA,0:CM),CNT(NA,NA,0:CM),
     &CNEW(NA,NA,0:CM))
      ALLOCATE(R1A(NR,-1:1))
      SOLD=ZEROC
      REACH=.FALSE.
      CNT=0.D0
      OVK=ONEC/VK(JE)
      DO IB=1,NL
        J=LIST(IB)
        IF(J.NE.IATL) THEN
          RHO01L=SRHO(IATL,J)
          TH01L=STH(IATL,J)
          PHI01L=SPH(IATL,J)
          CALL DJMN2(TH01L,RLM01,LF2,2)
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
                    R1A(IROW,MU1)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1),LF)*RL
     &M01(MU1,MFS,LF)
                  ELSE
                    R1A(IROW,MU1)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1),LF)*R
     &LM01(MU1,MFS,LF)
                  ENDIF
                ELSE
                  R1A(IROW,MU1)=ZEROC
                ENDIF
                SOLD(IROW,MU1+2,IATL,J,0)=COEF1*R1A(IROW,MU1)
              ENDDO
            ENDDO
          ENDDO
          REACH(IATL,J,0)=.TRUE.
          CNT(IATL,J,0)=1.D0
        ENDIF
      ENDDO
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order
C
      DNL=DBLE(NL-1)
      IF(NKEEP.GT.0) ALLOCATE(FPC(3,3,NA,NA,NKEEP),OFFC(NA,NA,NKEEP))
      DO KORD=2,NDIF
        SNEW=ZEROC
        RNEW=.FALSE.
        CNEW=0.D0
        IF(STREAM) THEN
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,IA,I,IB,L,MUI,MUO,IROW,FSC,FPJ,OFFJ,C,CN,OF)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
      ALLOCATE(FPJ(3,3,NA,NA),OFFJ(NA,NA))
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
C  Slab KATL<=NKEEP: built once (order 2), then copied from the cache
          IF(KATL.LE.NKEEP.AND.KORD.GT.2) THEN
            FPJ=FPC(:,:,:,:,KATL)
            OFFJ=OFFC(:,:,KATL)
          ELSE
            CALL EDGEDP_FPJ(J,NA,NL,LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT,IONLY)
            IF(KATL.LE.NKEEP) THEN
              FPC(:,:,:,:,KATL)=FPJ
              OFFC(:,:,KATL)=OFFJ
            ENDIF
          ENDIF
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFJ(L,I)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO MUI=1,3
                    DO MUO=1,3
                      FSC=FPJ(MUO,MUI,L,I)
                      DO IROW=1,NR
                        SNEW(IROW,MUO,J,L,CN)=SNEW(IROW,MUO,J,L,CN)+FSC*
     &SOLD(IROW,MUI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
      DEALLOCATE(FPJ,OFFJ)
C$OMP END PARALLEL
        ELSE
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(KATL,J,IA,I,IB,L,MUI,MUO,IROW,FSC,C,CN,OF)
C$OMP& SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFT(L,I,J)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO MUI=1,3
                    DO MUO=1,3
                      FSC=FP(MUO,MUI,L,I,J)
                      DO IROW=1,NR
                        SNEW(IROW,MUO,J,L,CN)=SNEW(IROW,MUO,J,L,CN)+FSC*
     &SOLD(IROW,MUI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        ENDIF
        TOT=0.D0
        DO IA=1,NL
          DO IB=1,NL
            DO C=0,CM
              TOT=TOT+CNEW(LIST(IA),LIST(IB),C)
            ENDDO
          ENDDO
        ENDDO
        EXPCT=DNL**KORD
        IF(CM.EQ.0.AND.IFWD.EQ.0) THEN
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
        ELSE
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' (unfiltered ',EXPCT
        ENDIF
C
C  Add the order KORD contribution to the PATHFAST buffer (thread slot 0)
C
        DO IA=1,NL
          J=LIST(IA)
          DO IB=1,NL
            L=LIST(IB)
            ANYR=.FALSE.
            DO C=0,CM
              IF(RNEW(J,L,C)) ANYR=.TRUE.
            ENDDO
            IF(ANYR) THEN
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              DO MU=-1,1
                DO IROW=1,NR
                  TSUM=SNEW(IROW,MU+2,J,L,0)
                  DO C=1,CM
                    TSUM=TSUM+SNEW(IROW,MU+2,J,L,C)
                  ENDDO
                  PF_Q(IROW,MU,J,L,0)=PF_Q(IROW,MU,J,L,0)+TSUM
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
        SOLD=SNEW
        REACH=RNEW
        CNT=CNEW
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,FP,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      PRINT '(A,I5,A,I3)','EDGEDP: ON, atoms ',NL,' NDIF ',NDIF
C  Keep the full table for the next call (cache)
      IF(USEC.AND.ALLOCATED(FP)) THEN
        CALL MOVE_ALLOC(FP,EC_FP)
        CALL MOVE_ALLOC(OFFT,EC_OFF)
        IF(.NOT.HIT) CALL EC_STORE(NA,NL,3,JE,LF2,IFWD,ISPHER,N_PROT,
     &LIST,ATY,IBWD,ZSURF,COSF,COSB)
      ENDIF
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,COSF,COSB)
      IF(ALLOCATED(FPC)) DEALLOCATE(FPC)
      IF(ALLOCATED(OFFC)) DEALLOCATE(OFFC)
      IF(ALLOCATED(FP)) DEALLOCATE(FP)
      IF(ALLOCATED(OFFT)) DEALLOCATE(OFFT)
      DEALLOCATE(REACH,RNEW,CNT,CNEW,R1A)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FPJ(J,NA,NL,LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,
     &JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT,IONLY)
C  Triple table slab Fp(MUo,MUi ; l ; i) for one middle atom J.
C  IONLY>0: only the triples with first atom I=IONLY (lazy order 2).
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER J,NA,NL,JE
      INTEGER LIST(NA),ATY(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),STH(NA,NA)
      REAL SPH(NA,NA),ZSURF
      COMPLEX SRHO(NA,NA)
      COMPLEX FPJ(3,3,NA,NA)
      INTEGER*1 OFFJ(NA,NA)
      INTEGER NPROT,EDGEDP_OFF,IONLY
      REAL COSF(NPROT),COSB(NPROT)
      INTEGER IA,I,IB,L,JTYPJ,KTYPL,MUI,MUO,LAMI,LAMO
      COMPLEX IC,ZEROC,RHOIJ,RHOJK,FSC
      REAL THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV
      REAL SMALL
      DATA SMALL /0.0001/
      IC=(0.,1.)
      ZEROC=(0.,0.)
      FPJ=ZEROC
      OFFJ=0
      JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J.AND.(IONLY.EQ.0.OR.I.EQ.IONLY)) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFJ(L,I)=EDGEDP_OFF(COSTHIJK,COSF(JTYPJ),
     &COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO MUI=-1,1
                  LAMI=LBD(MUI,0)
                  DO MUO=-1,1
                    LAMO=LBD(MUO,0)
                    FPJ(MUO+2,MUI+2,L,I)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      INTEGER FUNCTION EDGEDP_OFF(COSV,COSF,COSB,IB)
C  0/1 off-cone test of one scattering triple, identical to the tests in
C  FINDPATHS (IFWD=1).  COSF=cos(RTHFWD), COSB=cos(RTHBWD) of the type
C  of the scatterer, IB=IBWD of that type.
      REAL COSV,COSF,COSB,SMALL
      INTEGER IB
      DATA SMALL /0.0001/
      EDGEDP_OFF=0
      IF(IB.EQ.0) THEN
        IF(COSV.LT.COSF) EDGEDP_OFF=1
      ELSE
        IF((COSV.GT.COSB).AND.(COSV.LT.-SMALL)) EDGEDP_OFF=1
        IF((COSV.LT.COSF).AND.(COSV.GE.0.)) EDGEDP_OFF=1
      ENDIF
      RETURN
      END
C
C=======================================================================
C
C  EDGEDP_RUN_G : Rehr-Albers orders NO=2,3 (NLAM=(NO+1)(NO+2)/2 terms).
C
C  Separate code path (dispatched from EDGEDP_RUN on PF_NO); the NO=1
C  routines EDGEDP_RUN and EDGEDP_FPJ are not touched.  Same recurrence as
C  for NO=1 with the three mu-components replaced by the NLAM lambda=(mu,nu)
C  components, lambda=LBD(mu,nu):
C     FP_G(lamO,lamI,l,i,j) = F(1,lamO,lamI,1) exp(i rho_jl)/R_jl DW(i,j,l)
C     S_1(row,lam1)   = CEX(1)/k R1(row,lam1)      (same R1 as PATHACC_G:
C                       nu1<=MIN(LF,NO/2), |mu1|<=MIN(LF-nu1,NO-2nu1),
C                       zero elsewhere)
C     S_(k+1)(lamO,j,l) = sum_(lamI,i) FP_G(lamO,lamI,l,i,j) S_k(lamI,i,j)
C  and the result summed over the off-cone count c is added to
C  PF_Q(row,lamJ,j,l,0), exactly the quantity PATHACC_G accumulates.
C  MATDIF is called as in the enumeration (I_ABS=0 is set by FINDPATHS
C  before its inner loop), F is used as a full NLAM x NLAM block.
C
C  OpenMP: parallel over the middle atom j.  Every shared array is written
C  only at index j: FP_G(:,:,:,:,j) (build), SNEW(:,:,j,:,:), RNEW(j,:,:),
C  CNEW(j,:,:) (recurrence); the streaming slabs FPJ/OFFJ are private.
C  SOLD/REACH/CNT are read-only inside the parallel region.
C
C  Memory (bytes), NA atoms, NR rows, NLAM, CM+1 counts, NTOMP threads:
C   full table : (8 NLAM^2+1) NA^3 + 2*8 NR NLAM NA^2 (CM+1) + 24 NA^2 (CM+1)
C   streaming  : 2*8 NR NLAM NA^2 (CM+1) + 24 NA^2 (CM+1)
C                + (8 NLAM^2+1) NA^2 NTOMP
C  Streaming is chosen if the full-table FP part exceeds 1.5e9 bytes (or
C  MSSPEC_EDGEDP_STREAM=1); OFF if the chosen total exceeds 3.0e9 bytes.
C
      SUBROUTINE EDGEDP_RUN_G(IATL,JE,ZSURF,NTOMP)
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
      USE EDGEDP_CACHE_MOD
C
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL LAZY2,USEC,HIT
      INTEGER IONLY
C
      INTEGER NA,NL,KTYP,KNUM,KATL,I,J,L,K,IA,IB,IR,IM,MU1,MU,LAMI,LAMO
      INTEGER LF,MFS,IROW,NN,KORD,JTYPJ,KTYPL,NR,NLAM,NU1,NU1MX,MU1MX
      INTEGER MU1G,LAM1,LAMJ
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPG
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: SOLD,SNEW
      LOGICAL, ALLOCATABLE, DIMENSION(:,:,:) :: REACH,RNEW
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:,:,:) :: CNT,CNEW
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFT
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:) :: OFFJ
      REAL, ALLOCATABLE, DIMENSION(:) :: COSF,COSB
      INTEGER CM,C,CN,OF,EDGEDP_OFF,KT
      COMPLEX TSUM
      LOGICAL ANYR
      DOUBLE PRECISION TOT,EXPCT,DNL
      DOUBLE PRECISION BFP,BST,BYTES
      LOGICAL STREAM
      CHARACTER*8 STRENV
      INTEGER STRLEN,STRSTAT
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: FPJ
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
C  Slab cache for streaming mode (STREAMFIX 2026-11-21)
      DOUBLE PRECISION BUDG,SLB,EDGEDP_BUDGET
      INTEGER NKEEP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:,:) :: FPC
      INTEGER*1, ALLOCATABLE, DIMENSION(:,:,:) :: OFFC
C
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,RHO01L
      COMPLEX HLM01(0:NO_ST_M,0:NL_M-1)
      COMPLEX RHOIJ,RHOJK,COMPL1
      REAL R1X,R1Y,R1Z,CT,THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,TH01L,PHI01L
      REAL SMALL
      COMPLEX FSC
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: R1A
C
      DATA SMALL /0.0001/
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NA=PF_NAT
      NR=PF_NROW
      NLAM=PF_NLAM
      PF_EDGEDP=.FALSE.
      CALL SYSTEM_CLOCK(TC0,TCR)
C
C  Atom list (global atom indices, with their types)
C
      ALLOCATE(LIST(NA),ATY(NA))
      CM=0
      IF(IFWD.EQ.1) CM=MAX(0,MIN(NTHOUT,NDIF-1))
      ALLOCATE(COSF(N_PROT),COSB(N_PROT))
      COSF=1.
      COSB=-1.
      IF(IFWD.EQ.1) THEN
        DO KT=1,N_PROT
          COSF(KT)=COS(RTHFWD(KT))
          IF(IBWD(KT).EQ.1) COSB(KT)=COS(RTHBWD(KT))
        ENDDO
        PRINT '(A,I3)','EDGEDP: forward filter, off-cone limit CM =',CM
      ENDIF
      ATY=0
      NL=0
      DO KTYP=1,N_PROT
        DO KNUM=1,NATYP(KTYP)
          KATL=NCORR(KNUM,KTYP)
          IF(KATL.GE.1.AND.KATL.LE.NA) THEN
            NL=NL+1
            LIST(NL)=KATL
            ATY(KATL)=KTYP
          ENDIF
        ENDDO
      ENDDO
C
C  Memory estimate and mode (formulas in the header comment)
C
      BFP=(8.D0*DBLE(NLAM)**2+1.D0)*DBLE(NA)**3
      BYTES=BFP+2.D0*8.D0*DBLE(NR)*DBLE(NLAM)*DBLE(NA)**2*DBLE(CM+1)+
     &24.D0*DBLE(NA)**2*DBLE(CM+1)
      BUDG=EDGEDP_BUDGET()
      STREAM=BFP.GT.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STREAM=.TRUE.
      ENDIF
C  Lazy order 2 and table cache (header comment)
      CALL EC_SWITCHES(NDIF,ISPEED,IDCM,LAZY2,USEC)
      HIT=.FALSE.
      IF(USEC) HIT=EC_MATCH(NA,NL,NLAM,JE,LF2,IFWD,ISPHER,N_PROT,LIST,
     &ATY,IBWD,ZSURF,COSF,COSB)
      IF(.NOT.HIT) CALL EC_DROP()
      IF(HIT) THEN
        STREAM=.FALSE.
        LAZY2=.FALSE.
        PRINT '(A)','EDGEDP: table cache HIT (triple table reused)'
      ELSE
        IF(USEC) PRINT '(A)','EDGEDP: table cache MISS'
        IF(LAZY2) THEN
          STREAM=.TRUE.
          PRINT '(A)','EDGEDP: lazy order 2, triples (emitter,j,l) only'
        ENDIF
      ENDIF
      IONLY=0
      IF(LAZY2) IONLY=IATL
      NKEEP=0
      IF(STREAM) THEN
        BYTES=2.D0*8.D0*DBLE(NR)*DBLE(NLAM)*DBLE(NA)**2*DBLE(CM+1)+
     &24.D0*DBLE(NA)**2*DBLE(CM+1)+(8.D0*DBLE(NLAM)**2+1.D0)*
     &DBLE(NA)**2*DBLE(NTOMP)
C  Keep as many j-slabs as fit in the budget left after the state
        SLB=(8.D0*DBLE(NLAM)**2+1.D0)*DBLE(NA)**2
        NKEEP=INT(MAX(0.D0,BUDG-BYTES)/SLB)
        NKEEP=MIN(NKEEP,NL)
        IF(LAZY2) NKEEP=0
        BYTES=BYTES+SLB*DBLE(NKEEP)
      ENDIF
      PRINT '(A,I2,A,I3,A,A,A,F10.1,A)','EDGEDP: RA order NO=',PF_NO,
     &' NLAM=',NLAM,' mode ',TRIM(MERGE('streaming ','full table',
     &STREAM)),' estimated memory ',BYTES/1.D6,' MB'
      IF(STREAM) PRINT '(A,I5,A,I5,A,F8.2,A)','EDGEDP: streaming, '
     &//'slabs cached ',NKEEP,' of ',NL,' (budget ',BUDG/1.D9,' GB)'
      IF(BYTES.GT.2.D0*BUDG) THEN
        PRINT '(A,F8.1,A)','EDGEDP: OFF (state arrays would need ',
     &BYTES/1.D6,' MB)'
        DEALLOCATE(LIST,ATY,COSF,COSB)
        RETURN
      ENDIF
C
C  Segment geometry for every ordered pair
C
      ALLOCATE(SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA))
      ALLOCATE(STH(NA,NA),SPH(NA,NA),SRHO(NA,NA))
      SX=0.
      SY=0.
      SZ=0.
      SR=1.
      STH=0.
      SPH=0.
      SRHO=ZEROC
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IB,J,IA,I,CTROIS1,COMPL1,PHIJK) SCHEDULE(STATIC)
      DO IB=1,NL
        J=LIST(IB)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            SX(I,J)=SYM_AT(1,J)-SYM_AT(1,I)
            SY(I,J)=SYM_AT(2,J)-SYM_AT(2,I)
            SZ(I,J)=SYM_AT(3,J)-SYM_AT(3,I)
            SR(I,J)=SQRT(SX(I,J)*SX(I,J)+SY(I,J)*SY(I,J)+SZ(I,J)*SZ(I,J))
            SRHO(I,J)=VK(JE)*SR(I,J)
            CTROIS1=SZ(I,J)/SR(I,J)
            IF(CTROIS1.GT.1.) THEN
              CTROIS1=1.
            ELSEIF(CTROIS1.LT.-1.) THEN
              CTROIS1=-1.
            ENDIF
            STH(I,J)=ACOS(CTROIS1)
            COMPL1=SX(I,J)+IC*SY(I,J)
            CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
            SPH(I,J)=PHIJK
          ENDIF
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
      CALL SYSTEM_CLOCK(TC1)
C
C  Triple table FP_G(lamO,lamI ; l ; i ; j)  (scalar factors included)
C
      IF(HIT) THEN
        CALL MOVE_ALLOC(EC_FP,FPG)
        CALL MOVE_ALLOC(EC_OFF,OFFT)
      ENDIF
      IF(.NOT.STREAM.AND..NOT.HIT) THEN
      ALLOCATE(FPG(NLAM,NLAM,NA,NA,NA),OFFT(NA,NA,NA))
      FPG=ZEROC
      OFFT=0
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,JTYPJ,IA,I,IB,L,KTYPL,THIJ,PHIIJ,THJK,PHIJK,RHOIJ,
C$OMP& RHOJK,CTROIS1,COSTHIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV,AIJK,BIJK,
C$OMP& CIJK,FSC,LAMI,LAMO)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
C$OMP DO SCHEDULE(DYNAMIC)
      DO KATL=1,NL
        J=LIST(KATL)
        JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFT(L,I,J)=EDGEDP_OFF(COSTHIJK,
     &COSF(JTYPJ),COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO LAMI=1,NLAM
                  DO LAMO=1,NLAM
                    FPG(LAMO,LAMI,L,I,J)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDDO
C$OMP END DO
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_FTEST',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1.AND.ALLOCATED(FPG)) THEN
        IF(STRENV(1:1).EQ.'1') CALL EDGEDP_FTEST(NA,NL,NLAM,LIST,ATY,
     &STH,SPH,SRHO,SR,FPG,JE)
      ENDIF
C
C  First state S_1(IATL,a1) = CEX(1)/k * R1(row,lam1)  (as PATHACC_G)
C
      ALLOCATE(SOLD(NR,NLAM,NA,NA,0:CM),SNEW(NR,NLAM,NA,NA,0:CM))
      ALLOCATE(REACH(NA,NA,0:CM),RNEW(NA,NA,0:CM),CNT(NA,NA,0:CM),
     &CNEW(NA,NA,0:CM))
      ALLOCATE(R1A(NR,NLAM))
      SOLD=ZEROC
      REACH=.FALSE.
      CNT=0.D0
      OVK=ONEC/VK(JE)
      DO IB=1,NL
        J=LIST(IB)
        IF(J.NE.IATL) THEN
          RHO01L=SRHO(IATL,J)
          TH01L=STH(IATL,J)
          PHI01L=SPH(IATL,J)
          CALL DJMN2(TH01L,RLM01,LF2,2)
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
              DO LAM1=1,NLAM
                R1A(IROW,LAM1)=ZEROC
              ENDDO
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  IF(ISPEED.EQ.1) THEN
                    R1A(IROW,LAM1)=CFM*TL(LF,1,1,JE)*HLM01(ABS(MU1G)+NU1,
     &LF)*RLM01(MU1G,MFS,LF)
                  ELSE
                    R1A(IROW,LAM1)=CFM*TLT(LF,1,1,JE)*HLM01(ABS(MU1G)+NU1
     &,LF)*RLM01(MU1G,MFS,LF)
                  ENDIF
                ENDDO
              ENDDO
              DO LAM1=1,NLAM
                SOLD(IROW,LAM1,IATL,J,0)=COEF1*R1A(IROW,LAM1)
              ENDDO
            ENDDO
          ENDDO
          REACH(IATL,J,0)=.TRUE.
          CNT(IATL,J,0)=1.D0
        ENDIF
      ENDDO
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order
C
      DNL=DBLE(NL-1)
      IF(NKEEP.GT.0) ALLOCATE(FPC(NLAM,NLAM,NA,NA,NKEEP),
     &OFFC(NA,NA,NKEEP))
      DO KORD=2,NDIF
        SNEW=ZEROC
        RNEW=.FALSE.
        CNEW=0.D0
        IF(STREAM) THEN
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(KATL,J,IA,I,IB,L,LAMI,LAMO,IROW,FSC,FPJ,OFFJ,C,CN,OF)
      CALL OMP_SE_THREAD_INIT(OMP_GET_THREAD_NUM())
      ALLOCATE(FPJ(NLAM,NLAM,NA,NA),OFFJ(NA,NA))
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
C  Slab KATL<=NKEEP: built once (order 2), then copied from the cache
          IF(KATL.LE.NKEEP.AND.KORD.GT.2) THEN
            FPJ=FPC(:,:,:,:,KATL)
            OFFJ=OFFC(:,:,KATL)
          ELSE
            CALL EDGEDP_FPJ_G(J,NA,NL,NLAM,LIST,ATY,SX,SY,SZ,SR,STH,
     &SPH,SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,N_PROT,IONLY)
            IF(KATL.LE.NKEEP) THEN
              FPC(:,:,:,:,KATL)=FPJ
              OFFC(:,:,KATL)=OFFJ
            ENDIF
          ENDIF
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFJ(L,I)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO LAMI=1,NLAM
                    DO LAMO=1,NLAM
                      FSC=FPJ(LAMO,LAMI,L,I)
                      DO IROW=1,NR
                        SNEW(IROW,LAMO,J,L,CN)=SNEW(IROW,LAMO,J,L,CN)+FSC
     &*SOLD(IROW,LAMI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END DO
      DEALLOCATE(FPJ,OFFJ)
C$OMP END PARALLEL
        ELSE
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(KATL,J,IA,I,IB,L,LAMI,LAMO,IROW,FSC,C,CN,OF)
C$OMP& SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              DO IB=1,NL
                L=LIST(IB)
                IF(L.NE.J) THEN
                  OF=OFFT(L,I,J)
                  DO C=0,CM-OF
                    CN=C+OF
                    IF(REACH(I,J,C)) THEN
                  RNEW(J,L,CN)=.TRUE.
                  CNEW(J,L,CN)=CNEW(J,L,CN)+CNT(I,J,C)
                  DO LAMI=1,NLAM
                    DO LAMO=1,NLAM
                      FSC=FPG(LAMO,LAMI,L,I,J)
                      DO IROW=1,NR
                        SNEW(IROW,LAMO,J,L,CN)=SNEW(IROW,LAMO,J,L,CN)+FSC
     &*SOLD(IROW,LAMI,I,J,C)
                      ENDDO
                    ENDDO
                  ENDDO
                    ENDIF
                  ENDDO
                ENDIF
              ENDDO
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        ENDIF
        TOT=0.D0
        DO IA=1,NL
          DO IB=1,NL
            DO C=0,CM
              TOT=TOT+CNEW(LIST(IA),LIST(IB),C)
            ENDDO
          ENDDO
        ENDDO
        EXPCT=DNL**KORD
        IF(CM.EQ.0.AND.IFWD.EQ.0) THEN
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
        ELSE
          PRINT '(A,I3,A,F18.0,A,F18.0)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' (unfiltered ',EXPCT
        ENDIF
C
C  Add the order KORD contribution to the PATHFAST buffer (thread slot 0)
C
        DO IA=1,NL
          J=LIST(IA)
          DO IB=1,NL
            L=LIST(IB)
            ANYR=.FALSE.
            DO C=0,CM
              IF(RNEW(J,L,C)) ANYR=.TRUE.
            ENDDO
            IF(ANYR) THEN
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              DO LAMJ=1,NLAM
                DO IROW=1,NR
                  TSUM=SNEW(IROW,LAMJ,J,L,0)
                  DO C=1,CM
                    TSUM=TSUM+SNEW(IROW,LAMJ,J,L,C)
                  ENDDO
                  PF_Q(IROW,LAMJ,J,L,0)=PF_Q(IROW,LAMJ,J,L,0)+TSUM
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
        SOLD=SNEW
        REACH=RNEW
        CNT=CNEW
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,FP,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      PRINT '(A,I5,A,I3,A,I2,A,I3)','EDGEDP: ON, atoms ',NL,' NDIF ',
     &NDIF,' NO ',PF_NO,' NLAM ',NLAM
C  Keep the full table for the next call (cache)
      IF(USEC.AND.ALLOCATED(FPG)) THEN
        CALL MOVE_ALLOC(FPG,EC_FP)
        CALL MOVE_ALLOC(OFFT,EC_OFF)
        IF(.NOT.HIT) CALL EC_STORE(NA,NL,NLAM,JE,LF2,IFWD,ISPHER,N_PROT,
     &LIST,ATY,IBWD,ZSURF,COSF,COSB)
      ENDIF
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,COSF,COSB)
      IF(ALLOCATED(FPC)) DEALLOCATE(FPC)
      IF(ALLOCATED(OFFC)) DEALLOCATE(OFFC)
      IF(ALLOCATED(FPG)) DEALLOCATE(FPG)
      IF(ALLOCATED(OFFT)) DEALLOCATE(OFFT)
      DEALLOCATE(REACH,RNEW,CNT,CNEW,R1A)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FPJ_G(J,NA,NL,NLAM,LIST,ATY,SX,SY,SZ,SR,STH,SPH,
     &SRHO,JE,ZSURF,FPJ,OFFJ,COSF,COSB,NPROT,IONLY)
C  Triple table slab FP_G(lamO,lamI ; l ; i) for one middle atom J.
C  Must be called from a thread prepared by OMP_SE_THREAD_INIT.
C
      USE DIM_MOD
      USE APPROX_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE ROT_MOD
      USE SCATMAT_MOD , F => F21
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE OMP_SE_MOD, ONLY : OMP_SE_THREAD_INIT
C
      INTEGER J,NA,NL,NLAM,JE
      INTEGER LIST(NA),ATY(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),STH(NA,NA)
      REAL SPH(NA,NA),ZSURF
      COMPLEX SRHO(NA,NA)
      COMPLEX FPJ(NLAM,NLAM,NA,NA)
      INTEGER*1 OFFJ(NA,NA)
      INTEGER NPROT,EDGEDP_OFF,IONLY
      REAL COSF(NPROT),COSB(NPROT)
      INTEGER IA,I,IB,L,JTYPJ,KTYPL,LAMI,LAMO
      COMPLEX IC,ZEROC,RHOIJ,RHOJK,FSC
      REAL THIJ,THJK,PHIIJ,PHIJK,COSTHIJK,CTROIS1
      REAL AIJK,BIJK,CIJK,ZSURFJ,CSKZ2J,UJJ,XK2UJ2,DWV
      REAL SMALL
      DATA SMALL /0.0001/
      IC=(0.,1.)
      ZEROC=(0.,0.)
      FPJ=ZEROC
      OFFJ=0
      JTYPJ=ATY(J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J.AND.(IONLY.EQ.0.OR.I.EQ.IONLY)) THEN
            DO IB=1,NL
              L=LIST(IB)
              IF(L.NE.J) THEN
                KTYPL=ATY(L)
                THIJ=STH(I,J)
                PHIIJ=SPH(I,J)
                THJK=STH(J,L)
                PHIJK=SPH(J,L)
                RHOIJ=SRHO(I,J)
                RHOJK=SRHO(J,L)
                CTROIS1=SZ(J,L)/SR(J,L)
                IF(CTROIS1.GT.1.) THEN
                  CTROIS1=1.
                ELSEIF(CTROIS1.LT.-1.) THEN
                  CTROIS1=-1.
                ENDIF
                COSTHIJK=(SX(J,L)*SX(I,J)+SY(J,L)*SY(I,J)+SZ(J,L)*SZ(I,J)
     &)/(SR(J,L)*SR(I,J))
                IF(IFWD.EQ.1) OFFJ(L,I)=EDGEDP_OFF(COSTHIJK,COSF(JTYPJ),
     &COSB(JTYPJ),IBWD(JTYPJ))
                IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
                  DWV=1.
                ELSE
                  ZSURFJ=ZSURF-SZ(I,J)
                  IF(IDCM.EQ.1) THEN
                    UJ2(JTYPJ)=SIG2(SR(I,J),JTYPJ)
                  ENDIF
                  IF(ABS(ZSURFJ).LE.SMALL) THEN
                    IF(ABS(COSTHIJK-1.).GT.SMALL) THEN
                      CSKZ2J=(CTROIS1-COS(THIJ))*(CTROIS1-COS(THIJ))/(2.-
     &2.*COSTHIJK)
                    ELSE
                      CSKZ2J=1.
                    ENDIF
                    UJJ=UJ2(JTYPJ)*(1.+CSKZ2J*(RSJ-1.))
                  ELSE
                    UJJ=UJ2(JTYPJ)
                  ENDIF
                  IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                    XK2UJ2=VK2(JE)*UJJ
                    CALL DWSPH(JTYPJ,JE,XK2UJ2,TLT,ISPEED)
                  ENDIF
                  IF(IDWSPH.EQ.1) THEN
                    DWV=1.
                  ELSE
                    DWV=EXP(-VK2(JE)*UJJ*(1.-COSTHIJK))
                  ENDIF
                ENDIF
                CALL EULER(THJK,PHIJK,THIJ,PHIIJ,AIJK,BIJK,CIJK,1)
                CALL MATDIF(NO,1,LF2,JTYPJ,KTYPL,JE,0,ISPEED,ISPHER,AIJK,
     &BIJK,CIJK,RHOIJ,RHOJK)
                FSC=CEXP(IC*RHOJK)/SR(J,L)*DWV
                DO LAMI=1,NLAM
                  DO LAMO=1,NLAM
                    FPJ(LAMO,LAMI,L,I)=F(1,LAMO,LAMI,1)*FSC
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      RETURN
      END
C
C=======================================================================
C
      DOUBLE PRECISION FUNCTION EDGEDP_BUDGET()
C  Memory budget in bytes for the edge-DP triple table (STREAMFIX
C  2026-11-21).  Env MSSPEC_EDGEDP_MAXGB (GB, default 1.5).  Full
C  table if it fits; else streaming with as many cached j-slabs as fit.
      CHARACTER*32 GBENV
      INTEGER GBLEN,GBSTAT,IOS
      DOUBLE PRECISION GB
      GB=1.5D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_MAXGB',GBENV,
     &GBLEN,GBSTAT)
      IF(GBSTAT.EQ.0.AND.GBLEN.GE.1) THEN
        READ(GBENV(1:GBLEN),*,IOSTAT=IOS) GB
        IF(IOS.NE.0.OR.GB.LE.0.D0) GB=1.5D0
      ENDIF
      EDGEDP_BUDGET=GB*1.D9
      RETURN
      END
C
C=======================================================================
C
C  FACTORISED EDGE RECURSION (2026-12-04, MSSPEC_EDGEDP_FACT=1)
C
C  MATDIF gives, for the triple i->j->l (general branch),
C    F(lam2,lam1) = 1/k sum_l (2l+1) t_l(j) H_jl(|mu2|+nu2,l) H_ij(nu1,l)
C                   EXPF(|mu1|,l)/EXPF(|mu2|,l) G_l(mu2,mu1)
C  with G_l the rotation factor of EULER(out,in) (EDGEDP_GROT).  If G_l
C  splits through a fixed reference direction into a factor of the
C  outgoing bond and a factor of the incoming bond, F is a sum over (l,m)
C  of OUT(j->l) x IN(i->j) and the recursion needs no triple table.
C
      SUBROUTINE EDGEDP_GROT(TH1,PH1,TH2,PH2,LMJ,G)
C  Rotation factor of MATDIF for EULER(TH1,PH1,TH2,PH2,.,1), for all
C  signed (p,q) in -l..l; p is the index of lambda2, q of lambda1.
      USE DIM_MOD
      REAL TH1,PH1,TH2,PH2
      INTEGER LMJ
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL RLM(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL A,B,C,SP,SQ
      INTEGER L,P,Q,AP,AQ
      COMPLEX IC
      IC=(0.,1.)
      CALL EULER(TH1,PH1,TH2,PH2,A,B,C,1)
      CALL DJMN(B,RLM,LMJ)
      DO L=0,LMJ
        DO P=-L,L
          AP=ABS(P)
          SP=1.
          IF(MOD(AP,2).EQ.1) SP=-1.
          DO Q=-L,L
            AQ=ABS(Q)
            SQ=1.
            IF(MOD(AQ,2).EQ.1) SQ=-1.
            IF(P.EQ.0.AND.Q.EQ.0) THEN
              G(P,Q,L)=RLM(0,0,L)
            ELSEIF(Q.EQ.0) THEN
              IF(P.GT.0) THEN
                G(P,Q,L)=RLM(AP,0,L)*CEXP(-IC*FLOAT(AP)*A)
              ELSE
                G(P,Q,L)=RLM(AP,0,L)*SP*CEXP(IC*FLOAT(AP)*A)
              ENDIF
            ELSEIF(P.EQ.0) THEN
              IF(Q.GT.0) THEN
                G(P,Q,L)=RLM(0,AQ,L)*SQ*CEXP(-IC*FLOAT(AQ)*C)
              ELSE
                G(P,Q,L)=RLM(0,AQ,L)*CEXP(IC*FLOAT(AQ)*C)
              ENDIF
            ELSEIF(P.GT.0.AND.Q.GT.0) THEN
              G(P,Q,L)=RLM(AP,AQ,L)*SQ*CEXP(-IC*(FLOAT(AQ)*C+FLOAT(AP)*A))
            ELSEIF(P.LT.0.AND.Q.GT.0) THEN
              G(P,Q,L)=RLM(AP,-AQ,L)*SP*CEXP(IC*(FLOAT(AP)*A-FLOAT(AQ)*C))
            ELSEIF(P.GT.0.AND.Q.LT.0) THEN
              G(P,Q,L)=RLM(AP,-AQ,L)*SQ*CEXP(IC*(FLOAT(AQ)*C-FLOAT(AP)*A))
            ELSE
              G(P,Q,L)=RLM(AP,AQ,L)*SP*CEXP(IC*(FLOAT(AQ)*C+FLOAT(AP)*A))
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_FTEST(NA,NL,NLAM,LIST,ATY,STH,SPH,SRHO,SR,FPG,
     &JE)
C  Test (MSSPEC_EDGEDP_FTEST=1): rebuild every triple matrix of the table
C  (a) from EDGEDP_GROT(out,in) directly, (b) through the reference
C  direction with G(out,in)=G(ref,in)G(out,ref), (c) with
C  G(out,in)=G(out,ref)G(ref,in); print the largest differences.
      USE DIM_MOD
      USE APPROX_MOD
      USE EXPFAC_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE TRANS_MOD
      USE INIT_L_MOD
      IMPLICIT NONE
      INTEGER NA,NL,NLAM,JE,LIST(NA),ATY(NA)
      REAL STH(NA,NA),SPH(NA,NA),SR(NA,NA)
      COMPLEX SRHO(NA,NA),FPG(NLAM,NLAM,NA,NA,NA)
      COMPLEX G0(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GA(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GB(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GC(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX GD(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX H1(0:NO_ST_M,0:NL_M-1),H2(0:NO_ST_M,0:NL_M-1)
      COMPLEX FA,FB,FC,FD,SA,SB,SC,SD,PRE,FSC,IC
      REAL THR,PHR,EA,EB,EC,ED,FMX,E1,E2,E3,E4,COSB,XA,XB,XC,WM
      INTEGER IA,IB,KA,I,J,L,LL,M,NO1,NO2,NU1,NU2,MU1,MU2,L1,L2,LMJ,JT
      INTEGER LMIN,NT,NBAD
      DATA THR,PHR /1.2345,0.5678/
      IC=(0.,1.)
      EA=0.
      EB=0.
      EC=0.
      ED=0.
      FMX=0.
      NT=0
      NBAD=0
      DO KA=1,NL
        J=LIST(KA)
        JT=ATY(J)
        LMJ=LMAX(JT,JE)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.EQ.J) CYCLE
          CALL POLHAN(ISPHER,MIN(NO,NO_ST_M),LMJ,SRHO(I,J),H1)
          CALL EDGEDP_GROT(THR,PHR,STH(I,J),SPH(I,J),LMJ,GA)
          CALL EDGEDP_GROT(STH(I,J),SPH(I,J),THR,PHR,LMJ,GD)
          DO IB=1,NL
            L=LIST(IB)
            IF(L.EQ.J) CYCLE
            NT=NT+1
            CALL POLHAN(ISPHER,MIN(NO,NO_ST_M),LMJ,SRHO(J,L),H2)
            CALL EDGEDP_GROT(STH(J,L),SPH(J,L),STH(I,J),SPH(I,J),LMJ,G0)
            CALL EDGEDP_GROT(STH(J,L),SPH(J,L),THR,PHR,LMJ,GB)
            CALL EDGEDP_GROT(THR,PHR,STH(J,L),SPH(J,L),LMJ,GC)
            FSC=CEXP(IC*SRHO(J,L))/SR(J,L)
            NO1=N_RA(JT)
            NO2=N_RA(ATY(L))
            COSB=0.
            E1=0.
            E2=0.
            E3=0.
            E4=0.
            DO NU1=0,NO1/2
              DO MU1=-(NO1-2*NU1),NO1-2*NU1
                L1=LBD(MU1,NU1)
                DO NU2=0,NO2/2
                  DO MU2=-(NO2-2*NU2),NO2-2*NU2
                    L2=LBD(MU2,NU2)
                    FA=(0.,0.)
                    FB=(0.,0.)
                    FC=(0.,0.)
                    FD=(0.,0.)
                    LMIN=MAX(NU1,ABS(MU1),ABS(MU2)+NU2)
                    DO LL=LMIN,LMJ
                      PRE=FLOAT(2*LL+1)*TL(LL,1,JT,JE)*H1(NU1,LL)*
     &H2(ABS(MU2)+NU2,LL)*EXPF(ABS(MU1),LL)/EXPF(ABS(MU2),LL)
                      SB=(0.,0.)
                      SC=(0.,0.)
                      SD=(0.,0.)
                      DO M=-LL,LL
                        WM=1.
                        IF(MOD(ABS(M),2).EQ.1) WM=-1.
                        SB=SB+GA(MU2,M,LL)*GB(M,MU1,LL)*WM
                        SC=SC+GC(MU2,M,LL)*GD(M,MU1,LL)*WM
                        SD=SD+GB(MU2,M,LL)*GA(M,MU1,LL)*WM
                      ENDDO
                      FA=FA+PRE*G0(MU2,MU1,LL)
                      FB=FB+PRE*SB
                      FC=FC+PRE*SC
                      FD=FD+PRE*SD
                    ENDDO
                    FA=FA*FSC/VK(JE)
                    FB=FB*FSC/VK(JE)
                    FC=FC*FSC/VK(JE)
                    FD=FD*FSC/VK(JE)
                    IF(NT.LE.40.AND.ABS(FA-FPG(L2,L1,L,I,J)).GT.1.E-4) PRINT '(A,3I4,2I3,2I3,4E12.4)',
     &'FDBG ijl mu1 nu1 mu2 nu2 FA FPG ',I,J,L,MU1,NU1,MU2,NU2,FA,
     &FPG(L2,L1,L,I,J)
                    FMX=MAX(FMX,ABS(FPG(L2,L1,L,I,J)))
                    E1=MAX(E1,ABS(FA-FPG(L2,L1,L,I,J)))
                    E2=MAX(E2,ABS(FB-FPG(L2,L1,L,I,J)))
                    E3=MAX(E3,ABS(FC-FPG(L2,L1,L,I,J)))
                    E4=MAX(E4,ABS(FD-FPG(L2,L1,L,I,J)))
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            EA=MAX(EA,E1)
            EB=MAX(EB,E2)
            EC=MAX(EC,E3)
            ED=MAX(ED,E4)
            IF(NBAD.LT.8.AND.E1.GT.1.E-4) THEN
              NBAD=NBAD+1
              PRINT '(A,3I5,3E12.4)','FTEST bad triple i,j,l, errA,B,C ',
     &I,J,L,E1,E3,E4
              CALL EULER(STH(J,L),SPH(J,L),STH(I,J),SPH(I,J),XA,XB,XC,1)
              PRINT '(A,3F12.7,E12.4,4F10.6)','FTEST   A,B,C, pi-B, thjl phjl thij phij',
     &XA,XB,XC,3.141593-ABS(XB),STH(J,L),SPH(J,L),STH(I,J),SPH(I,J)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      PRINT '(A,I9,A,E12.4)','FTEST triples ',NT,' max|F| ',FMX
      PRINT '(A,4E12.4)','FTEST max rel err (a) G(out,in) (b) G(ref,in)G(
     &out,ref) (c) G(ref,out)G(in,ref) (d) G(out,ref)G(ref,in): ',
     &EA/FMX,EB/FMX,EC/FMX,ED/FMX
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_GROTQ(TH1,PH1,TH2,PH2,LMJ,NQ,MODE,G)
C  Same matrix as EDGEDP_GROT, but only the entries that the factorised
C  recursion needs: MODE=1: all p, |q|<=NQ (factor of an incoming bond);
C  MODE=2: |p|<=NQ, all q (factor of an outgoing bond).
      USE DIM_MOD
      IMPLICIT NONE
      REAL TH1,PH1,TH2,PH2
      INTEGER LMJ,NQ,MODE
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      REAL RLM(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX EA(1-NL_M:NL_M-1),EC(1-NL_M:NL_M-1),IC
      REAL A,B,C,SP,SQ,R
      INTEGER L,P,Q,AP,AQ,P1,P2,Q1,Q2
      IC=(0.,1.)
      CALL EULER(TH1,PH1,TH2,PH2,A,B,C,1)
      CALL DJMN(B,RLM,LMJ)
      DO P=-LMJ,LMJ
        EA(P)=CEXP(-IC*FLOAT(P)*A)
        EC(P)=CEXP(-IC*FLOAT(P)*C)
      ENDDO
      DO L=0,LMJ
        IF(MODE.EQ.1) THEN
          P1=-L
          P2=L
          Q1=-MIN(L,NQ)
          Q2=MIN(L,NQ)
        ELSE
          P1=-MIN(L,NQ)
          P2=MIN(L,NQ)
          Q1=-L
          Q2=L
        ENDIF
        DO P=P1,P2
          AP=ABS(P)
          SP=1.
          IF(MOD(AP,2).EQ.1) SP=-1.
          DO Q=Q1,Q2
            AQ=ABS(Q)
            SQ=1.
            IF(MOD(AQ,2).EQ.1) SQ=-1.
C  G(p,q)=e^{-ipA} e^{-iqC} r(p,q), r as in EDGEDP_GROT
            IF(P.GE.0.AND.Q.GE.0) THEN
              R=RLM(AP,AQ,L)*SQ
            ELSEIF(P.LT.0.AND.Q.LT.0) THEN
              R=RLM(AP,AQ,L)*SP
            ELSEIF(P.LT.0) THEN
              R=RLM(AP,-AQ,L)*SP
            ELSEIF(P.EQ.0) THEN
              R=RLM(0,AQ,L)
            ELSE
              R=RLM(AP,-AQ,L)*SQ
            ENDIF
            G(P,Q,L)=R*EA(P)*EC(Q)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_BOND(MODE,TH,PH,RHO,RR,LMJ,NOB,NLAM,KM,
     &THR,PHR,FB)
C  Bond factor of the factorised recursion, for the bond with direction
C  (TH,PH), RHO=k R, length RR; LMJ = lmax of the middle atom, NOB = RA
C  order of the lambda index of this bond (type of the scatterer for an
C  incoming bond, of the next atom for an outgoing bond).
C  MODE=1 (incoming i->j):  FB(lam1,k) = EXPF(|mu1|,l) H(nu1,l) G(ref,in)(m,mu1)
C  MODE=2 (outgoing j->l):  FB(lam2,k) = H(|mu2|+nu2,l)/EXPF(|mu2|,l)
C                                        G(out,ref)(mu2,m) (-1)^m e^{i rho}/R
C  k = l*l+l+m+1.  Entries outside the Rehr-Albers range are zero.
      USE DIM_MOD
      USE APPROX_MOD
      USE EXPFAC_MOD
      USE LINLBD_MOD
      IMPLICIT NONE
      INTEGER MODE,LMJ,NOB,NLAM,KM
      REAL TH,PH,RR,THR,PHR,WM
      COMPLEX RHO,FB(NLAM,KM)
      COMPLEX G(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX H(0:NO_ST_M,0:NL_M-1),FSC,IC
      INTEGER L,M,K,NU,MU,LAM,NH
      IC=(0.,1.)
      FB=(0.,0.)
      NH=MIN(NOB,NO_ST_M,LMJ)
      CALL POLHAN(ISPHER,NH,LMJ,RHO,H)
      IF(MODE.EQ.1) THEN
        CALL EDGEDP_GROTQ(THR,PHR,TH,PH,LMJ,NOB,1,G)
        DO NU=0,NOB/2
          DO MU=-(NOB-2*NU),NOB-2*NU
            LAM=LBD(MU,NU)
            DO L=MAX(NU,ABS(MU)),LMJ
              DO M=-L,L
                K=L*L+L+M+1
                FB(LAM,K)=EXPF(ABS(MU),L)*H(NU,L)*G(M,MU,L)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ELSE
        CALL EDGEDP_GROTQ(TH,PH,THR,PHR,LMJ,NOB,2,G)
        FSC=CEXP(IC*RHO)/RR
        DO NU=0,NOB/2
          DO MU=-(NOB-2*NU),NOB-2*NU
            LAM=LBD(MU,NU)
            DO L=ABS(MU)+NU,LMJ
              DO M=-L,L
                K=L*L+L+M+1
                WM=1.
                IF(MOD(ABS(M),2).EQ.1) WM=-1.
                FB(LAM,K)=H(ABS(MU)+NU,L)/EXPF(ABS(MU),L)*G(MU,M,L)*WM*
     &FSC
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
      SUBROUTINE EDGEDP_RUN_F(IATL,JE,ZSURF,NTOMP,DONE)
C  Factorised edge recursion (header comment above EDGEDP_GROT):
C     W_n(j)  = sum_(i/=j) IN(i->j) S_n(i,j)            (K x NR per j)
C     S_(n+1)(j,l) = OUT(j->l) D(j) W_n(j),  D(j) = (2l+1) t_l(j)/k
C  Cost per order 2 N^2 K NLAM NR, K=(lmax+1)^2; memory: the states, and
C  the bond factors 2*8 K NLAM N^2 bytes if they fit in the budget (else
C  they are rebuilt at every order, per middle atom, 2*8 K NLAM N bytes
C  per thread).  No triple table.  DONE=.FALSE. if a setting couples the
C  incoming and the outgoing bond (filters, Debye-Waller factor of the
C  triple); the caller then runs the triple-table recursion.
      USE DIM_MOD
      USE APPROX_MOD
      USE COEFRLM_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE EXPFAC_MOD
      USE EXPROT_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE ISO_C_BINDING
      IMPLICIT NONE
      INTEGER IATL,JE,NTOMP
      REAL ZSURF
      LOGICAL DONE
C
      INTERFACE
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_IS_BUILT()
     &    BIND(C,NAME='edgedp_gpu_is_built')
          USE ISO_C_BINDING, ONLY: C_INT
        END FUNCTION EDGEDP_GPU_IS_BUILT
        SUBROUTINE EDGEDP_GPU_FREE()
     &    BIND(C,NAME='edgedp_gpu_free')
        END SUBROUTINE EDGEDP_GPU_FREE
        SUBROUTINE EDGEDP_GPU_SYNC()
     &    BIND(C,NAME='edgedp_gpu_sync')
        END SUBROUTINE EDGEDP_GPU_SYNC
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_INIT_V2(NR,NLAM,KM,LMXA,NL,
     &    NUI,NUO,NPROT,IATL_C,ISPHER,PF_NO,PF_ORD_ON,NL_M,NO_ST_M,
     &    N_MU_M,N_NU_M,THR,PHR,H_IN_TH,H_IN_PH,H_IN_RHO,H_IN_RR,
     &    H_IN_LMJ,H_IN_NOB,H_OUT_TH,H_OUT_PH,H_OUT_RHO,H_OUT_RR,
     &    H_OUT_LMJ,H_OUT_NOB,H_CF,H_EXPR,H_EXPF,H_LBD,H_DK,H_TLK,
     &    H_IDI,H_IDO,H_ATY,H_S1,MAXGB) BIND(C,NAME='edgedp_gpu_init_v2')
          USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT,C_DOUBLE,
     &      C_FLOAT_COMPLEX
          INTEGER(C_INT), VALUE :: NR,NLAM,KM,LMXA,NL,NUI,NUO,NPROT
          INTEGER(C_INT), VALUE :: IATL_C,ISPHER,PF_NO,PF_ORD_ON
          INTEGER(C_INT), VALUE :: NL_M,NO_ST_M,N_MU_M,N_NU_M
          REAL(C_FLOAT), VALUE :: THR,PHR
          REAL(C_FLOAT) :: H_IN_TH(*),H_IN_PH(*),H_IN_RR(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_IN_RHO(*)
          INTEGER(C_INT) :: H_IN_LMJ(*),H_IN_NOB(*)
          REAL(C_FLOAT) :: H_OUT_TH(*),H_OUT_PH(*),H_OUT_RR(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_OUT_RHO(*)
          INTEGER(C_INT) :: H_OUT_LMJ(*),H_OUT_NOB(*)
          REAL(C_FLOAT) :: H_CF(*),H_EXPR(*),H_EXPF(*)
          INTEGER(C_INT) :: H_LBD(*),H_IDI(*),H_IDO(*),H_ATY(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_DK(*),H_TLK(*),H_S1(*)
          REAL(C_DOUBLE), VALUE :: MAXGB
        END FUNCTION EDGEDP_GPU_INIT_V2
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_STEP_V2(KORD,WREN_RE,WREN_IM,
     &    FLUSH_ORD,H_TAU_ORD) BIND(C,NAME='edgedp_gpu_step_v2')
          USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT,C_FLOAT_COMPLEX
          INTEGER(C_INT), VALUE :: KORD,FLUSH_ORD
          REAL(C_FLOAT), VALUE :: WREN_RE,WREN_IM
          COMPLEX(C_FLOAT_COMPLEX) :: H_TAU_ORD(*)
        END FUNCTION EDGEDP_GPU_STEP_V2
      END INTERFACE
C
      INTEGER NA,NL,NR,NLAM,KM,LMXA,KT,KTYP,KNUM,KATL,IA,IB,I,J,L,K,LL
      INTEGER M,JT,LMJ,KORD,LF,MFS,IROW,NN,IM,NU1,NU1MX,MU1MX,MU1G,LAM1
      INTEGER LAMJ,MU,NUI,NUO,IU,IA_EMIT,TID,LB,U1,IA0,IA1,N_REACH
      INTEGER U_BLK(64)
      INTEGER, ALLOCATABLE, DIMENSION(:) :: LIST,ATY
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: IDI,IDO,REPI,REPO
      INTEGER, ALLOCATABLE, DIMENSION(:) :: KLM,KRA
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: FINU_T,FOUTU
      LOGICAL USEBLAS,DIRECT,USEGPU,GPUOK,KLM_SAME,BLAS1_OK,LIST_IDENT
      LOGICAL BLAS_EXP1
      REAL, ALLOCATABLE, DIMENSION(:,:) :: SX,SY,SZ,SR,STH,SPH
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: SRHO
      COMPLEX, ALLOCATABLE, TARGET, DIMENSION(:,:,:,:) :: SOLD,SNEW,STMP
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:,:) :: SBUF_ORD
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: DK,TLK,FIN1,R1A_P
      COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: HLM01_P
      REAL, ALLOCATABLE, DIMENSION(:,:,:) :: RLM01_P
      TYPE EDGEDP_THR_BUF
        COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: WT
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: T2,FIN,FOUT
      END TYPE EDGEDP_THR_BUF
      TYPE(EDGEDP_THR_BUF), ALLOCATABLE, TARGET :: TBUF(:)
      COMPLEX, CONTIGUOUS, POINTER :: P_S2(:,:),P_FIN(:,:),P_FOUT(:,:),
     &P_T2(:,:)
      LOGICAL, ALLOCATABLE, DIMENSION(:) :: RJ,RJ_NEXT
      DOUBLE PRECISION, ALLOCATABLE, DIMENSION(:) :: CJ,CJ_NEXT
      INTEGER(C_INT) :: IATL_C,GSTAT,ORD_FLG
      INTEGER(C_INT), ALLOCATABLE, DIMENSION(:) :: ATY_C,IN_LMJ,IN_NOB,
     &  OUT_LMJ,OUT_NOB
      INTEGER(C_INT), ALLOCATABLE, DIMENSION(:,:) :: IDI_C,IDO_C
      REAL(C_FLOAT), ALLOCATABLE, DIMENSION(:) :: IN_TH,IN_PH,IN_RR,
     &  OUT_TH,OUT_PH,OUT_RR
      COMPLEX(C_FLOAT_COMPLEX), ALLOCATABLE, DIMENSION(:) :: IN_RHO,
     &  OUT_RHO
      COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: S1_C,TAU_ORD_ADD
      COMPLEX(C_FLOAT_COMPLEX) :: TAU_ORD_DUM(1)
      DOUBLE PRECISION :: T_GEOM,T_BOND,T_S1,T_REC,SUM_CJ
      INTEGER JAT,ILF,INDF,INDJ,KMAXJ
      REAL(C_DOUBLE) :: GPUMAXGB
      CHARACTER*32 GPUGBENV
      INTEGER GPULEN,GPUSTAT,GPU_IOS,JB,LA
      INTEGER*8 TC_S0,TC_S1
      DOUBLE PRECISION TOT,EXPCT,DNL,BUDG,BTAB,EDGEDP_BUDGET
      LOGICAL STORE,OK
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,RHO01L,COMPL1,WREN,WT_K
      REAL CTROIS1,PHIJK,TH01L,PHI01L,THR,PHR,CMAX,XJ,YJ,ZJ,DX,DY,DZ,RR
      REAL SQRT2L1
      CHARACTER*8 STRENV
      CHARACTER*16 STRENV16
      CHARACTER*32 RCENV
      INTEGER STRLEN,STRSTAT,RCLEN,RCSTAT,RCIOS
      DOUBLE PRECISION RCUT
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      DONE=.FALSE.
      NA=PF_NAT
      NR=PF_NROW
      NLAM=PF_NLAM
C  Conditions: no filter, no triple-dependent Debye-Waller factor
      OK=(IFWD.EQ.0).AND.(IPW.EQ.0).AND.(ILENGTH.EQ.0).AND.(I_NO.EQ.0)
     &.AND.(ISPEED.EQ.1)
      IF(IDWSPH.NE.1) THEN
        IF(IDCM.EQ.1) OK=.FALSE.
        DO KT=1,N_PROT
          IF(UJ2(KT).GT.1.E-15) OK=.FALSE.
        ENDDO
      ENDIF
      IF(.NOT.OK) THEN
        PRINT '(A)','EDGEDP: factorised recursion not applicable '//
     &'(filter, ISPEED or Debye-Waller factor); triple table used'
        RETURN
      ENDIF
      CALL SYSTEM_CLOCK(TC0,TCR)
      ALLOCATE(LIST(NA),ATY(NA))
      ATY=0
      NL=0
      DO KTYP=1,N_PROT
        DO KNUM=1,NATYP(KTYP)
          KATL=NCORR(KNUM,KTYP)
          IF(KATL.GE.1.AND.KATL.LE.NA) THEN
            NL=NL+1
            LIST(NL)=KATL
            ATY(KATL)=KTYP
          ENDIF
        ENDDO
      ENDDO
      LMXA=0
      DO KT=1,N_PROT
        LMXA=MAX(LMXA,LMAX(KT,JE))
      ENDDO
      KM=(LMXA+1)**2
C  CGEMM by default when OpenBLAS can be pinned to 1 thread (or when
C  OPENBLAS_NUM_THREADS=1 / NTOMP=1); MSSPEC_EDGEDP_BLAS=0 forces MATMUL
      USEBLAS=.FALSE.
      BLAS_EXP1=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_BLAS',STRENV16,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1.AND.STRENV16(1:1).EQ.'0') THEN
        USEBLAS=.FALSE.
      ELSE
        IF(STRSTAT.EQ.0.AND.STRLEN.GE.1.AND.STRENV16(1:1).EQ.'1')
     &BLAS_EXP1=.TRUE.
        CALL EDGEDP_OPENBLAS_1THR(BLAS1_OK)
        IF(BLAS1_OK) THEN
          USEBLAS=.TRUE.
        ELSEIF(BLAS_EXP1) THEN
          USEBLAS=.TRUE.
        ELSEIF(NTOMP.EQ.1) THEN
          USEBLAS=.TRUE.
        ELSE
          CALL GET_ENVIRONMENT_VARIABLE('OPENBLAS_NUM_THREADS',
     &STRENV16,STRLEN,STRSTAT)
          IF(STRSTAT.EQ.0.AND.STRLEN.GE.1.AND.STRLEN.LE.16) THEN
            IF(TRIM(ADJUSTL(STRENV16(1:STRLEN))).EQ.'1') USEBLAS=.TRUE.
          ENDIF
        ENDIF
      ENDIF
      DIRECT=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_DIRECT',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') DIRECT=.TRUE.
      ENDIF
      RCUT=0.D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_RCUT',RCENV,
     &RCLEN,RCSTAT)
      IF(RCSTAT.EQ.0.AND.RCLEN.GE.1) THEN
        READ(RCENV(1:RCLEN),*,IOSTAT=RCIOS) RCUT
        IF(RCIOS.NE.0) RCUT=0.D0
      ENDIF
      IF(RCUT.GT.0.D0) THEN
        CALL EDGEDP_RUN_F_SPARSE(IATL,JE,ZSURF,NTOMP,NL,LIST,ATY,
     &KM,LMXA,USEBLAS,RCUT,DONE)
        DEALLOCATE(LIST,ATY)
        RETURN
      ENDIF
C
C  Segment geometry for every ordered pair (parallel first-touch)
C
      ALLOCATE(SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA))
      ALLOCATE(STH(NA,NA),SPH(NA,NA),SRHO(NA,NA))
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IB,J,IA,I,XJ,YJ,ZJ,DX,DY,DZ,RR,CTROIS1,COMPL1,PHIJK)
C$OMP& SCHEDULE(STATIC)
      DO IB=1,NL
        J=LIST(IB)
        XJ=SYM_AT(1,J)
        YJ=SYM_AT(2,J)
        ZJ=SYM_AT(3,J)
        DO IA=1,NL
          I=LIST(IA)
          IF(I.NE.J) THEN
            DX=XJ-SYM_AT(1,I)
            DY=YJ-SYM_AT(2,I)
            DZ=ZJ-SYM_AT(3,I)
            RR=SQRT(DX*DX+DY*DY+DZ*DZ)
            SX(I,J)=DX
            SY(I,J)=DY
            SZ(I,J)=DZ
            SR(I,J)=RR
            SRHO(I,J)=VK(JE)*RR
            CTROIS1=DZ/RR
            IF(CTROIS1.GT.1.) THEN
              CTROIS1=1.
            ELSEIF(CTROIS1.LT.-1.) THEN
              CTROIS1=-1.
            ENDIF
            STH(I,J)=ACOS(CTROIS1)
            COMPL1=DX+IC*DY
            CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
            SPH(I,J)=PHIJK
          ELSE
            SX(I,J)=0.
            SY(I,J)=0.
            SZ(I,J)=0.
            SR(I,J)=1.
            STH(I,J)=0.
            SPH(I,J)=0.
            SRHO(I,J)=ZEROC
          ENDIF
        ENDDO
      ENDDO
C$OMP END PARALLEL DO
      CALL EDGEDP_REFDIR(NA,NL,LIST,SX,SY,SZ,SR,THR,PHR,CMAX)
C  Middle-atom factor D(k,type) = (2l+1) t_l / k (-1)^m is in OUT; here
C  only (2l+1) t_l / k, per type
      ALLOCATE(DK(KM,N_PROT))
      DK=ZEROC
      DO KT=1,N_PROT
        DO LL=0,LMAX(KT,JE)
          DO M=-LL,LL
            DK(LL*LL+LL+M+1,KT)=FLOAT(2*LL+1)*TL(LL,1,KT,JE)/VK(JE)
          ENDDO
        ENDDO
      ENDDO
C
C  Distinct bonds.  IN(i->j) depends only on the bond vector R_j-R_i,
C  lmax of j and the RA order of j; OUT(j->l) without D only on R_l-R_j,
C  lmax of j and the RA order of l.  The t-matrix enters only through D,
C  applied per middle atom.  In a crystal cluster most pairs share a bond
C  vector, so the factors are stored once per distinct (vector, lmax, RA
C  order): IDI(i,j), IDO(j,l) point to them.  Vectors are compared after
C  rounding to 1E-4.
C
      ALLOCATE(IDI(NA,NA),IDO(NA,NA),REPI(2,NL*NL),REPO(2,NL*NL))
      ALLOCATE(KLM(NA),KRA(NA))
      KLM=0
      KRA=0
      DO IA=1,NL
        I=LIST(IA)
        KLM(I)=LMAX(ATY(I),JE)
        KRA(I)=N_RA(ATY(I))
      ENDDO
      KLM_SAME=.TRUE.
      IF(NL.GT.1) THEN
        DO IA=2,NL
          IF(KLM(LIST(IA)).NE.KLM(LIST(1))) THEN
            KLM_SAME=.FALSE.
            EXIT
          ENDIF
        ENDDO
      ENDIF
      CALL EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,1,IDI,NUI,REPI)
      IF(KLM_SAME) THEN
        NUO=NUI
        IF(NUI.GT.0) REPO(:,1:NUI)=REPI(:,1:NUI)
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED) PRIVATE(J)
C$OMP& SCHEDULE(STATIC)
        DO J=1,NA
          IDO(:,J)=IDI(:,J)
        ENDDO
C$OMP END PARALLEL DO
      ELSE
        CALL EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,2,IDO,NUO,REPO)
      ENDIF
      DEALLOCATE(KLM,KRA)
      BTAB=8.D0*DBLE(KM)*DBLE(NLAM)*DBLE(NUI+NUO)
      BUDG=EDGEDP_BUDGET()
      STORE=BTAB.LE.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STORE=.FALSE.
      ENDIF
      PRINT '(A,I2,A,I3,A,I4,A,I9,A,2I8,A,A,A,F10.1,A,L2,A,L2)',
     &'EDGEDP: FACTORISED, NO=',PF_NO,' NLAM=',NLAM,' K=',KM,
     &' pairs ',NL*(NL-1),' distinct bonds in/out ',NUI,NUO,
     &' bond factors ',TRIM(MERGE('stored  ','rebuilt ',STORE)),' (',
     &BTAB/1.D6,' MB if stored) BLAS',USEBLAS,' DIRECT',DIRECT
      PRINT '(A,2F8.4,A,F8.5)','EDGEDP: refdir th,ph ',THR,PHR,
     &' max|u.r| ',CMAX
      CALL SYSTEM_CLOCK(TC1)
C
C  GPU fast path (build bond factors + S_1 + recursion on device, keep Q in VRAM)
C
      USEGPU=.FALSE.
      IF(EDGEDP_GPU_IS_BUILT().EQ.1_C_INT) THEN
        USEGPU=.TRUE.
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_GPU',STRENV,
     &STRLEN,STRSTAT)
        IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
          IF(STRENV(1:1).EQ.'0') USEGPU=.FALSE.
        ENDIF
      ENDIF
      GPUMAXGB=0.D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_GPU_MAXGB',
     &GPUGBENV,GPULEN,GPUSTAT)
      IF(GPUSTAT.EQ.0.AND.GPULEN.GE.1) THEN
        READ(GPUGBENV(1:GPULEN),*,IOSTAT=GPU_IOS) GPUMAXGB
        IF(GPU_IOS.NE.0) GPUMAXGB=0.D0
      ENDIF
      GPUOK=.FALSE.
      IF(STORE.AND.USEGPU) THEN
        CALL SYSTEM_CLOCK(TC_S0)
        ALLOCATE(S1_C(NR,NLAM,NL),ATY_C(NL))
        ALLOCATE(IDI_C(NL,NL),IDO_C(NL,NL),TLK(KM,N_PROT))
        ALLOCATE(IN_TH(MAX(1,NUI)),IN_PH(MAX(1,NUI)),
     &IN_RHO(MAX(1,NUI)),IN_RR(MAX(1,NUI)),IN_LMJ(MAX(1,NUI)),
     &IN_NOB(MAX(1,NUI)))
        ALLOCATE(OUT_TH(MAX(1,NUO)),OUT_PH(MAX(1,NUO)),
     &OUT_RHO(MAX(1,NUO)),OUT_RR(MAX(1,NUO)),OUT_LMJ(MAX(1,NUO)),
     &OUT_NOB(MAX(1,NUO)))
        OVK=ONEC/VK(JE)
        IATL_C=-1_C_INT
        DO IB=1,NL
          J=LIST(IB)
          ATY_C(IB)=INT(ATY(J)-1,C_INT)
          IF(J.EQ.IATL) IATL_C=INT(IB-1,C_INT)
        ENDDO
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IB,J,RHO01L,TH01L,PHI01L,NN,EXP_F,COEF1,LF,NU1MX,MFS,
C$OMP& IROW,CFM,IM,NU1,MU1MX,MU1G,LAM1,SQRT2L1,RLM01_P,HLM01_P)
        ALLOCATE(RLM01_P(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
        ALLOCATE(HLM01_P(0:NO_ST_M,0:NL_M-1))
C$OMP DO SCHEDULE(STATIC)
        DO IB=1,NL
          J=LIST(IB)
          S1_C(:,:,IB)=ZEROC
          IF(J.NE.IATL) THEN
            RHO01L=SRHO(IATL,J)
            TH01L=STH(IATL,J)
            PHI01L=SPH(IATL,J)
            CALL DJMN(TH01L,RLM01_P,LF2)
            DO LF=LF1,LF2,ISTEP_LF
              SQRT2L1=SQRT(FLOAT(LF+LF+1))
              MU1MX=MIN(LF,NO)
              DO MFS=-LF,LF
                DO MU1G=-MU1MX,MU1MX
                  RLM01_P(MU1G,MFS,LF)=SQRT2L1*RLM01_P(MU1G,MFS,LF)/
     &EXPF(ABS(MU1G),LF)
                ENDDO
              ENDDO
            ENDDO
            NN=NO
            IF(NO.GT.LF2) NN=LF2
            CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01_P)
            EXP_F=CEXP(IC*PHI01L)
            COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
                DO NU1=0,NU1MX
                  MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                  DO MU1G=-MU1MX,MU1MX
                    LAM1=LBD(MU1G,NU1)
                    S1_C(IROW,LAM1,IB)=COEF1*CFM*TL(LF,1,1,JE)*
     &HLM01_P(ABS(MU1G)+NU1,LF)*RLM01_P(MU1G,MFS,LF)
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
C$OMP END DO
        DEALLOCATE(RLM01_P,HLM01_P)
C$OMP END PARALLEL
        CALL SYSTEM_CLOCK(TC_S1)
        TLK=ZEROC
        DO KT=1,N_PROT
          DO LL=0,LMAX(KT,JE)
            DO M=-LL,LL
              TLK(LL*LL+LL+M+1,KT)=TL(LL,1,KT,JE)
            ENDDO
          ENDDO
        ENDDO
        DO IU=1,NUI
          I=REPI(1,IU)
          J=REPI(2,IU)
          JT=ATY(J)
          IN_TH(IU)=STH(I,J)
          IN_PH(IU)=SPH(I,J)
          IN_RHO(IU)=SRHO(I,J)
          IN_RR(IU)=SR(I,J)
          IN_LMJ(IU)=INT(LMAX(JT,JE),C_INT)
          IN_NOB(IU)=INT(N_RA(JT),C_INT)
        ENDDO
        DO IU=1,NUO
          J=REPO(1,IU)
          L=REPO(2,IU)
          JT=ATY(J)
          OUT_TH(IU)=STH(J,L)
          OUT_PH(IU)=SPH(J,L)
          OUT_RHO(IU)=SRHO(J,L)
          OUT_RR(IU)=SR(J,L)
          OUT_LMJ(IU)=INT(LMAX(JT,JE),C_INT)
          OUT_NOB(IU)=INT(N_RA(ATY(L)),C_INT)
        ENDDO
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,J,IA,I,LA,L) SCHEDULE(STATIC)
        DO JB=1,NL
          J=LIST(JB)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J) THEN
              IDI_C(IA,JB)=INT(IDI(I,J)-1,C_INT)
            ELSE
              IDI_C(IA,JB)=-1_C_INT
            ENDIF
          ENDDO
          DO LA=1,NL
            L=LIST(LA)
            IF(L.NE.J) THEN
              IDO_C(LA,JB)=INT(IDO(J,L)-1,C_INT)
            ELSE
              IDO_C(LA,JB)=-1_C_INT
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        ORD_FLG=0_C_INT
        IF(PF_ORD_ON) ORD_FLG=1_C_INT
        GSTAT=EDGEDP_GPU_INIT_V2(INT(NR,C_INT),INT(NLAM,C_INT),
     &INT(KM,C_INT),INT(LMXA,C_INT),INT(NL,C_INT),INT(NUI,C_INT),
     &INT(NUO,C_INT),INT(N_PROT,C_INT),IATL_C,INT(ISPHER,C_INT),
     &INT(PF_NO,C_INT),ORD_FLG,INT(NL_M,C_INT),INT(NO_ST_M,C_INT),
     &INT(N_MU_M,C_INT),INT(N_NU_M,C_INT),REAL(THR,C_FLOAT),
     &REAL(PHR,C_FLOAT),IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB,OUT_TH,
     &OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,OUT_NOB,CF,EXPR,EXPF,LBD,DK,TLK,
     &IDI_C,IDO_C,ATY_C,S1_C,GPUMAXGB)
        CALL SYSTEM_CLOCK(TC2)
        IF(GSTAT.EQ.1_C_INT) THEN
          IF(PF_ORD_ON) ALLOCATE(TAU_ORD_ADD(KM,NR,NL))
          DNL=DBLE(NL-1)
          GPUOK=.TRUE.
          DO KORD=2,NDIF
            WREN=ONEC
            IF(I_REN.GE.1) WREN=C_REN(KORD)
            EXPCT=DNL**KORD
            IF(IATL_C.GE.0_C_INT) THEN
              TOT=EXPCT
            ELSE
              TOT=0.D0
            ENDIF
            PRINT '(A,I3,A,ES14.6,A,ES14.6)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
            IF(PF_ORD_ON) THEN
              GSTAT=EDGEDP_GPU_STEP_V2(INT(KORD,C_INT),
     &REAL(REAL(WREN),C_FLOAT),REAL(AIMAG(WREN),C_FLOAT),1_C_INT,
     &TAU_ORD_ADD)
            ELSE
              GSTAT=EDGEDP_GPU_STEP_V2(INT(KORD,C_INT),
     &REAL(REAL(WREN),C_FLOAT),REAL(AIMAG(WREN),C_FLOAT),0_C_INT,
     &TAU_ORD_DUM)
            ENDIF
            IF(GSTAT.NE.1_C_INT) THEN
              GPUOK=.FALSE.
              CALL EDGEDP_GPU_FREE()
              EXIT
            ENDIF
            IF(PF_ORD_ON) THEN
              DO JB=1,NL
                JAT=LIST(JB)
                KMAXJ=(LMAX(ATY(JAT),JE)+1)**2
                DO LF=LF1,LF2,ISTEP_LF
                  ILF=LF*LF+LF+1
                  DO MFS=-LF,LF
                    IROW=PF_ROWOFF(LF)+MFS+LF+1
                    INDF=ILF+MFS
                    DO INDJ=1,KMAXJ
                      PF_TAU_ORD(INDJ,INDF,JAT,KORD)=
     &PF_TAU_ORD(INDJ,INDF,JAT,KORD)+TAU_ORD_ADD(INDJ,IROW,JB)
                    ENDDO
                  ENDDO
                ENDDO
              ENDDO
            ENDIF
          ENDDO
          IF(GPUOK) THEN
            CALL EDGEDP_GPU_SYNC()
            CALL SYSTEM_CLOCK(TC4)
            IF(ALLOCATED(PF_GPU_LIST)) DEALLOCATE(PF_GPU_LIST)
            IF(ALLOCATED(PF_GPU_ATY)) DEALLOCATE(PF_GPU_ATY)
            ALLOCATE(PF_GPU_LIST(NL),PF_GPU_ATY(NL))
            PF_GPU_LIST(1:NL)=LIST(1:NL)
            PF_GPU_ATY(1:NL)=ATY(LIST(1:NL))
            PF_GPU_NL=NL
            PF_GPU_KM=KM
            PF_GPU_Q_READY=.TRUE.
            PF_EDGEDP=.TRUE.
            DONE=.TRUE.
            T_GEOM=DBLE(TC1-TC0)/TCR
            T_S1=DBLE(TC_S1-TC_S0)/TCR
            T_BOND=DBLE((TC2-TC1)-(TC_S1-TC_S0))/TCR
            IF(T_BOND.LT.0.D0) T_BOND=0.D0
            T_REC=DBLE(TC4-TC2)/TCR
            PRINT '(A,4F9.4)','EDGEDP: seconds geom,bond factors,S1,recur ',
     &T_GEOM,T_BOND,T_S1,T_REC
            PRINT '(A,I5,A,I3,A,I2,A,I3)',
     &'EDGEDP: ON (factorised) [GPU], atoms ',NL,' NDIF ',NDIF,' NO ',
     &PF_NO,' NLAM ',NLAM
            IF(ALLOCATED(TAU_ORD_ADD)) DEALLOCATE(TAU_ORD_ADD)
            DEALLOCATE(S1_C,ATY_C,IDI_C,IDO_C,TLK)
            DEALLOCATE(IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB)
            DEALLOCATE(OUT_TH,OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,OUT_NOB)
            DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,DK)
            DEALLOCATE(IDI,IDO,REPI,REPO)
            RETURN
          ENDIF
          IF(ALLOCATED(TAU_ORD_ADD)) DEALLOCATE(TAU_ORD_ADD)
        ENDIF
        DEALLOCATE(S1_C,ATY_C,IDI_C,IDO_C,TLK)
        DEALLOCATE(IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB)
        DEALLOCATE(OUT_TH,OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,OUT_NOB)
        CALL SYSTEM_CLOCK(TC1)
      ENDIF
C
C  Bond factors (CPU fallback): FINU_T(lam,k,u) and FOUTU(k,lam,u)
C
      IF(PF_GPU_LAZY_Q) CALL PATHFAST_ENSURE_Q()
      IF(STORE) THEN
        ALLOCATE(FINU_T(NLAM,KM,NUI),FOUTU(KM,NLAM,NUO))
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IU,I,J,L,JT,LMJ,K,FIN1)
        ALLOCATE(FIN1(NLAM,KM))
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NUI
          I=REPI(1,IU)
          J=REPI(2,IU)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          CALL EDGEDP_BOND(1,STH(I,J),SPH(I,J),SRHO(I,J),SR(I,J),LMJ,
     &N_RA(JT),NLAM,KM,THR,PHR,FIN1)
          FINU_T(:,:,IU)=FIN1
        ENDDO
C$OMP END DO
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NUO
          J=REPO(1,IU)
          L=REPO(2,IU)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          CALL EDGEDP_BOND(2,STH(J,L),SPH(J,L),SRHO(J,L),SR(J,L),LMJ,
     &N_RA(ATY(L)),NLAM,KM,THR,PHR,FIN1)
          DO K=1,KM
            FOUTU(K,:,IU)=FIN1(:,K)
          ENDDO
        ENDDO
C$OMP END DO
        DEALLOCATE(FIN1)
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
C
C  First state S_1(IA_EMIT,IB) = CEX(1)/k * R1(row,lam1) (parallel first-touch)
C
      ALLOCATE(SOLD(NR,NLAM,NL,NL),SNEW(NR,NLAM,NL,NL))
      ALLOCATE(RJ(NL),RJ_NEXT(NL),CJ(NL),CJ_NEXT(NL))
      IA_EMIT=0
      DO IB=1,NL
        IF(LIST(IB).EQ.IATL) THEN
          IA_EMIT=IB
          EXIT
        ENDIF
      ENDDO
      OVK=ONEC/VK(JE)
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IB,J,RHO01L,TH01L,PHI01L,NN,EXP_F,COEF1,LF,NU1MX,MFS,
C$OMP& IROW,CFM,IM,NU1,MU1MX,MU1G,LAM1,SQRT2L1,RLM01_P,HLM01_P,R1A_P)
      ALLOCATE(RLM01_P(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
      ALLOCATE(HLM01_P(0:NO_ST_M,0:NL_M-1))
      ALLOCATE(R1A_P(NR,NLAM))
C$OMP DO SCHEDULE(STATIC)
      DO IB=1,NL
        SOLD(:,:,:,IB)=ZEROC
        SNEW(:,:,:,IB)=ZEROC
        RJ(IB)=.FALSE.
        CJ(IB)=0.D0
        J=LIST(IB)
        IF(IA_EMIT.GT.0.AND.IB.NE.IA_EMIT) THEN
          RHO01L=SRHO(IATL,J)
          TH01L=STH(IATL,J)
          PHI01L=SPH(IATL,J)
          CALL DJMN(TH01L,RLM01_P,LF2)
          DO LF=LF1,LF2,ISTEP_LF
            SQRT2L1=SQRT(FLOAT(LF+LF+1))
            MU1MX=MIN(LF,NO)
            DO MFS=-LF,LF
              DO MU1G=-MU1MX,MU1MX
                RLM01_P(MU1G,MFS,LF)=SQRT2L1*RLM01_P(MU1G,MFS,LF)/
     &EXPF(ABS(MU1G),LF)
              ENDDO
            ENDDO
          ENDDO
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01_P)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/SR(IATL,J)*OVK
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
              DO LAM1=1,NLAM
                R1A_P(IROW,LAM1)=ZEROC
              ENDDO
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  R1A_P(IROW,LAM1)=CFM*TL(LF,1,1,JE)*
     &HLM01_P(ABS(MU1G)+NU1,LF)*RLM01_P(MU1G,MFS,LF)
                ENDDO
              ENDDO
              DO LAM1=1,NLAM
                SOLD(IROW,LAM1,IA_EMIT,IB)=COEF1*R1A_P(IROW,LAM1)
              ENDDO
            ENDDO
          ENDDO
          RJ(IB)=.TRUE.
          CJ(IB)=1.D0
        ENDIF
      ENDDO
C$OMP END DO
      DEALLOCATE(RLM01_P,HLM01_P,R1A_P)
C$OMP END PARALLEL
      CALL SYSTEM_CLOCK(TC3)
C
C  Recurrence over the order: one parallel loop over middle atom KATL (JB)
C  with compact 1..NL slabs and thread scratch allocated once across orders
C
      ALLOCATE(TBUF(0:NTOMP-1))
      LIST_IDENT=(NL.EQ.NA)
      IF(LIST_IDENT) THEN
        DO IA=1,NL
          IF(LIST(IA).NE.IA) THEN
            LIST_IDENT=.FALSE.
            EXIT
          ENDIF
        ENDDO
      ENDIF
      IF(PF_ORD_ON.AND.(.NOT.LIST_IDENT)) THEN
        ALLOCATE(SBUF_ORD(NR,NLAM,NA,NA))
      ENDIF
      DNL=DBLE(MAX(0,NL-1))
      DO KORD=2,NDIF
        WREN=ONEC
        IF(I_REN.GE.1) WREN=C_REN(KORD)
        SUM_CJ=SUM(CJ(1:NL))
        TOT=DNL*SUM_CJ
        N_REACH=COUNT(RJ(1:NL))
        DO LB=1,NL
          RJ_NEXT(LB)=(N_REACH.GT.MERGE(1,0,RJ(LB)))
          CJ_NEXT(LB)=SUM_CJ-CJ(LB)
        ENDDO
        EXPCT=DNL**KORD
        PRINT '(A,I3,A,ES14.6,A,ES14.6)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',EXPCT
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(TID,KATL,J,JT,LMJ,IA,I,LB,L,K,U_BLK,IA0,IA1,U1,
C$OMP& MU,LAMJ,IROW,WT_K,P_S2,P_FIN,P_FOUT,P_T2)
        TID=OMP_GET_THREAD_NUM()
        IF(.NOT.ALLOCATED(TBUF(TID)%WT)) THEN
          ALLOCATE(TBUF(TID)%WT(NR,KM))
          IF(.NOT.(STORE.AND.DIRECT)) THEN
            ALLOCATE(TBUF(TID)%T2(NR,NLAM,NL))
            ALLOCATE(TBUF(TID)%FOUT(KM,NLAM,NL))
          ENDIF
        ENDIF
        IF((.NOT.(STORE.AND.DIRECT)).AND.((.NOT.STORE).OR.
     &(KORD.GE.3)).AND.(.NOT.ALLOCATED(TBUF(TID)%FIN))) THEN
          ALLOCATE(TBUF(TID)%FIN(NLAM,NL,KM))
        ENDIF
C$OMP DO SCHEDULE(DYNAMIC)
        DO KATL=1,NL
          J=LIST(KATL)
          JT=ATY(J)
          LMJ=LMAX(JT,JE)
          IF(.NOT.RJ(KATL)) THEN
            SNEW(:,:,KATL,:)=ZEROC
            CYCLE
          ENDIF
          IF(STORE.AND.DIRECT) THEN
            SNEW(:,:,KATL,:)=ZEROC
            CALL EDGEDP_STEPJ(NR,NLAM,KM,NA,NL,LIST,J,KATL,
     &SOLD(1,1,1,KATL),IDI(1,J),FINU_T,NUI,IDO,FOUTU,NUO,DK(1,JT),
     &TBUF(TID)%WT,SNEW)
            DO LB=1,NL
              IF(LB.NE.KATL) THEN
                L=LIST(LB)
                IF(.NOT.PF_USED(J,L)) THEN
                  PF_USED(J,L)=.TRUE.
                  PF_RHO(J,L)=SRHO(J,L)
                  PF_TH(J,L)=STH(J,L)
                  PF_PH(J,L)=SPH(J,L)
                  PF_JT(J,L)=ATY(L)
                ENDIF
                IF(PF_NO.EQ.1) THEN
                  DO MU=-1,1
                    LAMJ=LBD(MU,0)
                    DO IROW=1,NR
                      PF_Q(IROW,MU,J,L,0)=PF_Q(IROW,MU,J,L,0)+
     &WREN*SNEW(IROW,LAMJ,KATL,LB)
                    ENDDO
                  ENDDO
                ELSE
                  DO LAMJ=1,NLAM
                    DO IROW=1,NR
                      PF_Q(IROW,LAMJ,J,L,0)=PF_Q(IROW,LAMJ,J,L,0)+
     &WREN*SNEW(IROW,LAMJ,KATL,LB)
                    ENDDO
                  ENDDO
                ENDIF
              ENDIF
            ENDDO
          ELSE
            IF(STORE.AND.KORD.EQ.2) THEN
              U1=IDI(IATL,J)
              IF(USEBLAS) THEN
                CALL CGEMM('N','N',NR,KM,NLAM,ONEC,
     &SOLD(1,1,IA_EMIT,KATL),NR,FINU_T(1,1,U1),NLAM,ZEROC,
     &TBUF(TID)%WT,NR)
              ELSE
                TBUF(TID)%WT=MATMUL(SOLD(:,:,IA_EMIT,KATL),
     &FINU_T(:,:,U1))
              ENDIF
            ELSE
              IF(STORE) THEN
                DO IA0=1,NL,64
                  IA1=MIN(IA0+63,NL)
                  DO IA=IA0,IA1
                    IF(IA.NE.KATL) THEN
                      U_BLK(IA-IA0+1)=IDI(LIST(IA),J)
                    ELSE
                      U_BLK(IA-IA0+1)=0
                    ENDIF
                  ENDDO
                  DO K=1,KM
                    DO IA=IA0,IA1
                      U1=U_BLK(IA-IA0+1)
                      IF(U1.NE.0) THEN
                        TBUF(TID)%FIN(:,IA,K)=FINU_T(:,K,U1)
                      ELSE
                        TBUF(TID)%FIN(:,IA,K)=ZEROC
                      ENDIF
                    ENDDO
                  ENDDO
                ENDDO
              ELSE
                CALL EDGEDP_SLABS(J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST,ATY,
     &STH,SPH,SRHO,SR,DK(:,JT),THR,PHR,TBUF(TID)%FIN,TBUF(TID)%FOUT)
              ENDIF
              IF(USEBLAS) THEN
                CALL CGEMM('N','N',NR,KM,NLAM*NL,ONEC,SOLD(1,1,1,KATL),
     &NR,TBUF(TID)%FIN,NLAM*NL,ZEROC,TBUF(TID)%WT,NR)
              ELSE
                P_S2(1:NR,1:NLAM*NL)=>SOLD(:,:,:,KATL)
                P_FIN(1:NLAM*NL,1:KM)=>TBUF(TID)%FIN
                TBUF(TID)%WT=MATMUL(P_S2,P_FIN)
              ENDIF
            ENDIF
            IF(STORE) THEN
              DO LB=1,NL
                IF(LB.NE.KATL) THEN
                  TBUF(TID)%FOUT(:,:,LB)=FOUTU(:,:,IDO(J,LIST(LB)))
                ELSE
                  TBUF(TID)%FOUT(:,:,LB)=ZEROC
                ENDIF
              ENDDO
              DO K=1,KM
                WT_K=DK(K,JT)
                DO IROW=1,NR
                  TBUF(TID)%WT(IROW,K)=TBUF(TID)%WT(IROW,K)*WT_K
                ENDDO
              ENDDO
            ENDIF
            IF(USEBLAS) THEN
              CALL CGEMM('N','N',NR,NLAM*NL,KM,ONEC,TBUF(TID)%WT,NR,
     &TBUF(TID)%FOUT,KM,ZEROC,TBUF(TID)%T2,NR)
            ELSE
              P_FOUT(1:KM,1:NLAM*NL)=>TBUF(TID)%FOUT
              P_T2(1:NR,1:NLAM*NL)=>TBUF(TID)%T2
              P_T2=MATMUL(TBUF(TID)%WT,P_FOUT)
            ENDIF
            DO LB=1,NL
              IF(LB.EQ.KATL) THEN
                SNEW(:,:,KATL,LB)=ZEROC
                CYCLE
              ENDIF
              SNEW(:,:,KATL,LB)=TBUF(TID)%T2(:,:,LB)
              L=LIST(LB)
              IF(.NOT.PF_USED(J,L)) THEN
                PF_USED(J,L)=.TRUE.
                PF_RHO(J,L)=SRHO(J,L)
                PF_TH(J,L)=STH(J,L)
                PF_PH(J,L)=SPH(J,L)
                PF_JT(J,L)=ATY(L)
              ENDIF
              IF(PF_NO.EQ.1) THEN
                DO MU=-1,1
                  LAMJ=LBD(MU,0)
                  DO IROW=1,NR
                    PF_Q(IROW,MU,J,L,0)=PF_Q(IROW,MU,J,L,0)+
     &WREN*TBUF(TID)%T2(IROW,LAMJ,LB)
                  ENDDO
                ENDDO
              ELSE
                DO LAMJ=1,NLAM
                  DO IROW=1,NR
                    PF_Q(IROW,LAMJ,J,L,0)=PF_Q(IROW,LAMJ,J,L,0)+
     &WREN*TBUF(TID)%T2(IROW,LAMJ,LB)
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDIF
        ENDDO
C$OMP END DO
C$OMP END PARALLEL
        IF(PF_ORD_ON) THEN
          IF(LIST_IDENT) THEN
            CALL PATHFAST_FLUSH_ORD(SNEW,KORD,JE)
          ELSE
            SBUF_ORD=ZEROC
            DO LB=1,NL
              L=LIST(LB)
              DO JB=1,NL
                J=LIST(JB)
                SBUF_ORD(:,:,J,L)=SNEW(:,:,JB,LB)
              ENDDO
            ENDDO
            CALL PATHFAST_FLUSH_ORD(SBUF_ORD,KORD,JE)
          ENDIF
        ENDIF
C  Swap the state arrays (no copy)
        CALL MOVE_ALLOC(SOLD,STMP)
        CALL MOVE_ALLOC(SNEW,SOLD)
        CALL MOVE_ALLOC(STMP,SNEW)
        RJ=RJ_NEXT
        CJ=CJ_NEXT
      ENDDO
      CALL SYSTEM_CLOCK(TC4)
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,bond factors,S1,recur ',
     &DBLE(TC1-TC0)/TCR,DBLE(TC2-TC1)/TCR,DBLE(TC3-TC2)/TCR,
     &DBLE(TC4-TC3)/TCR
      PF_EDGEDP=.TRUE.
      DONE=.TRUE.
      PRINT '(A,I5,A,I3,A,I2,A,I3)','EDGEDP: ON (factorised), atoms ',
     &NL,' NDIF ',NDIF,' NO ',PF_NO,' NLAM ',NLAM
      DEALLOCATE(TBUF)
      IF(ALLOCATED(SBUF_ORD)) DEALLOCATE(SBUF_ORD)
      DEALLOCATE(LIST,ATY,SX,SY,SZ,SR,STH,SPH,SRHO,SOLD,SNEW,DK)
      DEALLOCATE(RJ,RJ_NEXT,CJ,CJ_NEXT)
      DEALLOCATE(IDI,IDO,REPI,REPO)
      IF(ALLOCATED(FINU_T)) DEALLOCATE(FINU_T)
      IF(ALLOCATED(FOUTU)) DEALLOCATE(FOUTU)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_OPENBLAS_1THR(OK)
C  Pin OpenBLAS to 1 thread via dlsym so CGEMM is safe inside OpenMP.
      USE ISO_C_BINDING
      IMPLICIT NONE
      LOGICAL OK
      INTERFACE
        TYPE(C_FUNPTR) FUNCTION EDGEDP_C_DLSYM(HANDLE,SYMBOL)
     &    BIND(C,NAME='dlsym')
          USE ISO_C_BINDING, ONLY: C_PTR,C_FUNPTR,C_CHAR
          TYPE(C_PTR), VALUE :: HANDLE
          CHARACTER(KIND=C_CHAR), DIMENSION(*) :: SYMBOL
        END FUNCTION EDGEDP_C_DLSYM
      END INTERFACE
      ABSTRACT INTERFACE
        SUBROUTINE EDGEDP_OB_SET_I(NTHR) BIND(C)
          USE ISO_C_BINDING, ONLY: C_INT
          INTEGER(C_INT), VALUE :: NTHR
        END SUBROUTINE EDGEDP_OB_SET_I
      END INTERFACE
      TYPE(C_FUNPTR) :: FNPTR
      PROCEDURE(EDGEDP_OB_SET_I), POINTER :: PSET
      OK=.FALSE.
      FNPTR=EDGEDP_C_DLSYM(C_NULL_PTR,
     &'openblas_set_num_threads'//C_NULL_CHAR)
      IF(C_ASSOCIATED(FNPTR)) THEN
        CALL C_F_PROCPOINTER(FNPTR,PSET)
        CALL PSET(1_C_INT)
        OK=.TRUE.
      ENDIF
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_UNIQ(NA,NL,LIST,KLM,KRA,SX,SY,SZ,MODE,ID,NU,REP)
C  Distinct bonds of the factorised recursion.  For every ordered pair
C  (a,b) of listed atoms, a/=b, the key is the bond vector (SX,SY,SZ)(a,b)
C  rounded to 1E-4, lmax KLM and RA order KRA: MODE=1 (incoming bond
C  a->b of middle atom b): KLM(b),KRA(b); MODE=2 (outgoing bond a->b of
C  middle atom a): KLM(a),KRA(b).  ID(a,b) = number of the distinct bond, NU = how
C  many, REP(:,u) = one pair (a,b) of bond u.  Open-addressing hash table.
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NA),KLM(NA),KRA(NA),MODE,ID(NA,NA),NU
      INTEGER REP(2,NL*NL)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA)
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: HTAB,NHTAB
      INTEGER*8 TS,TMAX,NTS,MASK,NMASK,H,H2,IH
      INTEGER IA,IB,A,B,KX,KY,KZ,T1,T2
      TS=1024_8
      TMAX=2_8*INT(NL,8)*INT(NL,8)
      DO WHILE(TS.LT.TMAX.AND.TS.LT.131072_8)
        TS=TS*2_8
      ENDDO
      MASK=TS-1_8
      ALLOCATE(HTAB(6,0:TS-1))
      HTAB=0
      ID=0
      NU=0
      DO IA=1,NL
        A=LIST(IA)
        DO IB=1,NL
          B=LIST(IB)
          IF(A.EQ.B) CYCLE
          KX=NINT(SX(A,B)*1.E4)
          KY=NINT(SY(A,B)*1.E4)
          KZ=NINT(SZ(A,B)*1.E4)
          IF(MODE.EQ.1) THEN
            T1=KLM(B)
            T2=KRA(B)
          ELSE
            T1=KLM(A)
            T2=KRA(B)
          ENDIF
          H=IAND(INT(KX,8)*73856093_8+INT(KY,8)*19349663_8+
     &INT(KZ,8)*83492791_8+INT(T1,8)*1000003_8+INT(T2,8)*7919_8,MASK)
          DO
            IF(HTAB(6,H).EQ.0) THEN
              NU=NU+1
              HTAB(1,H)=KX
              HTAB(2,H)=KY
              HTAB(3,H)=KZ
              HTAB(4,H)=T1
              HTAB(5,H)=T2
              HTAB(6,H)=NU
              REP(1,NU)=A
              REP(2,NU)=B
              ID(A,B)=NU
              IF(2_8*INT(NU,8).GE.TS) THEN
                NTS=TS*2_8
                NMASK=NTS-1_8
                ALLOCATE(NHTAB(6,0:NTS-1))
                NHTAB=0
                DO IH=0_8,TS-1_8
                  IF(HTAB(6,IH).NE.0) THEN
                    H2=IAND(INT(HTAB(1,IH),8)*73856093_8+
     &INT(HTAB(2,IH),8)*19349663_8+INT(HTAB(3,IH),8)*83492791_8+
     &INT(HTAB(4,IH),8)*1000003_8+INT(HTAB(5,IH),8)*7919_8,NMASK)
                    DO
                      IF(NHTAB(6,H2).EQ.0) THEN
                        NHTAB(:,H2)=HTAB(:,IH)
                        EXIT
                      ENDIF
                      H2=IAND(H2+1_8,NMASK)
                    ENDDO
                  ENDIF
                ENDDO
                CALL MOVE_ALLOC(NHTAB,HTAB)
                TS=NTS
                MASK=NMASK
              ENDIF
              EXIT
            ELSEIF(HTAB(1,H).EQ.KX.AND.HTAB(2,H).EQ.KY.AND.
     &HTAB(3,H).EQ.KZ.AND.HTAB(4,H).EQ.T1.AND.HTAB(5,H).EQ.T2) THEN
              ID(A,B)=HTAB(6,H)
              EXIT
            ENDIF
            H=IAND(H+1_8,MASK)
          ENDDO
        ENDDO
      ENDDO
      DEALLOCATE(HTAB)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_SLABS(J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST,ATY,STH,
     &SPH,SRHO,SR,DKJ,THR,PHR,FIN,FOUT)
C  Bond factors of one middle atom J, rebuilt (factorised recursion
C  without stored factors): FIN(lam,ia,k) for i->J, FOUT(k,lam,ia) for J->i.
      USE RA_MOD
      IMPLICIT NONE
      INTEGER J,JT,LMJ,JE,NA,NL,NLAM,KM,LIST(NA),ATY(NA)
      REAL STH(NA,NA),SPH(NA,NA),SR(NA,NA),THR,PHR
      COMPLEX SRHO(NA,NA),DKJ(KM),FIN(NLAM,NL,KM),FOUT(KM,NLAM,NL)
      COMPLEX FB(NLAM,KM)
      INTEGER IA,I,K
      DO IA=1,NL
        I=LIST(IA)
        IF(I.NE.J) THEN
          CALL EDGEDP_BOND(1,STH(I,J),SPH(I,J),SRHO(I,J),SR(I,J),LMJ,
     &N_RA(JT),NLAM,KM,THR,PHR,FB)
          DO K=1,KM
            FIN(:,IA,K)=FB(:,K)
          ENDDO
          CALL EDGEDP_BOND(2,STH(J,I),SPH(J,I),SRHO(J,I),SR(J,I),LMJ,
     &N_RA(ATY(I)),NLAM,KM,THR,PHR,FB)
          DO K=1,KM
            FOUT(K,:,IA)=FB(:,K)*DKJ(K)
          ENDDO
        ELSE
          DO K=1,KM
            FIN(:,IA,K)=(0.,0.)
          ENDDO
          FOUT(:,:,IA)=(0.,0.)
        ENDIF
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_STEPJ(NR,NLAM,KM,NA,NL,LIST,J,JB,SJ,IDIJ,
     &FINU_T,NUI,IDO,FOUTU,NUO,DKJ,WTT,SNEW)
C  One step of the factorised recursion for the middle atom J, read
C  directly from the distinct-bond factors (no gathered slabs):
C     WTT(k,r) = D(k) sum_(ia/=jb) sum_lam S(r,lam,ia,jb) FINU_T(lam,k,IDI(i,J))
C     SNEW(r,lam,jb,lb) = sum_k WTT(k,r) FOUTU(k,lam,IDO(J,l))
C  Zero entries of S are skipped (at order 2 only the edges from the
C  emitter are non-zero).
      IMPLICIT NONE
      INTEGER NR,NLAM,KM,NA,NL,LIST(NA),J,JB,NUI,NUO,IDIJ(NA),IDO(NA,NA)
      COMPLEX SJ(NR,NLAM,NL),FINU_T(NLAM,KM,NUI),FOUTU(KM,NLAM,NUO)
      COMPLEX DKJ(KM),WTT(KM,NR),SNEW(NR,NLAM,NL,NL),C
      INTEGER IA,I,LB,L,LAM,R,U,K
      WTT=(0.,0.)
      DO IA=1,NL
        IF(IA.EQ.JB) CYCLE
        I=LIST(IA)
        U=IDIJ(I)
        DO LAM=1,NLAM
          DO R=1,NR
            C=SJ(R,LAM,IA)
            IF(C.EQ.(0.,0.)) CYCLE
            DO K=1,KM
              WTT(K,R)=WTT(K,R)+C*FINU_T(LAM,K,U)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      DO R=1,NR
        DO K=1,KM
          WTT(K,R)=WTT(K,R)*DKJ(K)
        ENDDO
      ENDDO
      DO LB=1,NL
        IF(LB.EQ.JB) CYCLE
        L=LIST(LB)
        U=IDO(J,L)
        DO LAM=1,NLAM
          DO R=1,NR
            C=(0.,0.)
            DO K=1,KM
              C=C+WTT(K,R)*FOUTU(K,LAM,U)
            ENDDO
            SNEW(R,LAM,JB,LB)=C
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_REFDIR(NA,NL,LIST,SX,SY,SZ,SR,THR,PHR,CMAX)
C  Pick a deterministic reference direction (THR,PHR) minimizing
C  max |u . r_hat| across all bonds in the cluster so that no Euler
C  rotation is near 0 or pi for any crystal orientation.
      USE OMP_LIB
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NA)
      REAL SX(NA,NA),SY(NA,NA),SZ(NA,NA),SR(NA,NA),THR,PHR,CMAX
      INTEGER KC,IA,IB,I,J
      REAL THC,PHC,ZC,UX,UY,UZ,CM,D,BEST
      THR=1.2345
      PHR=0.5678
      CMAX=0.
      IF(NL.LE.1) RETURN
      BEST=2.
      DO KC=1,16
        IF(KC.EQ.1) THEN
          THC=1.2345
          PHC=0.5678
        ELSE
          ZC=1.0-(FLOAT(KC-1)-0.5)/16.0
          THC=ACOS(ZC)
          PHC=MOD(FLOAT(KC-1)*2.3999632,6.2831853)
        ENDIF
        UX=SIN(THC)*COS(PHC)
        UY=SIN(THC)*SIN(PHC)
        UZ=COS(THC)
        CM=0.
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(IB,J,IA,I,D)
C$OMP& REDUCTION(MAX:CM) SCHEDULE(STATIC)
        DO IB=1,NL
          J=LIST(IB)
          DO IA=1,NL
            I=LIST(IA)
            IF(I.NE.J.AND.SR(I,J).GT.1.E-6) THEN
              D=ABS((SX(I,J)*UX+SY(I,J)*UY+SZ(I,J)*UZ)/SR(I,J))
              IF(D.GT.CM) CM=D
            ENDIF
          ENDDO
        ENDDO
C$OMP END PARALLEL DO
        IF(CM.LT.BEST) THEN
          BEST=CM
          THR=THC
          PHR=PHC
        ENDIF
      ENDDO
      CMAX=BEST
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_RUN_F_SPARSE(IATL,JE,ZSURF,NTOMP,NL,LIST,ATY,
     &KM,LMXA,USEBLAS,RCUT,DONE)
C  Sparse neighbor-graph factorised edge recursion (MSSPEC_EDGEDP_RCUT > 0):
C  O(N * Z) memory and compute instead of O(N^2), on both GPU and CPU.
      USE DIM_MOD
      USE APPROX_MOD
      USE COEFRLM_MOD
      USE COOR_MOD
      USE C_RENORM_MOD
      USE DEBWAL_MOD
      USE EXPFAC_MOD
      USE EXPROT_MOD
      USE INIT_L_MOD
      USE LINLBD_MOD
      USE RA_MOD
      USE TLDW_MOD
      USE TRANS_MOD
      USE VARIA_MOD
      USE PATHFAST_MOD
      USE RENORM_MOD, ONLY : I_REN
      USE OMP_LIB
      USE ISO_C_BINDING
      IMPLICIT NONE
      INTEGER IATL,JE,NTOMP,NL,KM,LMXA
      INTEGER LIST(NL),ATY(PF_NAT)
      REAL ZSURF
      LOGICAL USEBLAS,DONE
      DOUBLE PRECISION RCUT
C
      INTERFACE
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_IS_BUILT()
     &    BIND(C,NAME='edgedp_gpu_is_built')
          USE ISO_C_BINDING, ONLY: C_INT
        END FUNCTION EDGEDP_GPU_IS_BUILT
        SUBROUTINE EDGEDP_GPU_FREE()
     &    BIND(C,NAME='edgedp_gpu_free')
        END SUBROUTINE EDGEDP_GPU_FREE
        SUBROUTINE EDGEDP_GPU_SYNC()
     &    BIND(C,NAME='edgedp_gpu_sync')
        END SUBROUTINE EDGEDP_GPU_SYNC
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_INIT_SPARSE(NR,NLAM,KM,LMXA,
     &    NL,N_EDGES,MAX_DEG_IN,NUI,NUO,NPROT,IATL_C,ISPHER,PF_NO,
     &    PF_ORD_ON,NL_M,NO_ST_M,N_MU_M,N_NU_M,THR,PHR,H_IN_TH,H_IN_PH,
     &    H_IN_RHO,H_IN_RR,H_IN_LMJ,H_IN_NOB,H_OUT_TH,H_OUT_PH,
     &    H_OUT_RHO,H_OUT_RR,H_OUT_LMJ,H_OUT_NOB,H_CF,H_EXPR,H_EXPF,
     &    H_LBD,H_DK,H_TLK,H_IN_OFF,H_EDGE_SRC,H_EDGE_UIN,H_EDGE_UOUT,
     &    H_EMIT_UIN,H_ATY,H_S1,MAXGB,NDIF)
     &    BIND(C,NAME='edgedp_gpu_init_sparse')
          USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT,C_DOUBLE,
     &      C_FLOAT_COMPLEX
          INTEGER(C_INT), VALUE :: NR,NLAM,KM,LMXA,NL,N_EDGES
          INTEGER(C_INT), VALUE :: MAX_DEG_IN,NUI,NUO,NPROT,IATL_C
          INTEGER(C_INT), VALUE :: ISPHER,PF_NO,PF_ORD_ON
          INTEGER(C_INT), VALUE :: NL_M,NO_ST_M,N_MU_M,N_NU_M,NDIF
          REAL(C_FLOAT), VALUE :: THR,PHR
          REAL(C_FLOAT) :: H_IN_TH(*),H_IN_PH(*),H_IN_RR(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_IN_RHO(*)
          INTEGER(C_INT) :: H_IN_LMJ(*),H_IN_NOB(*)
          REAL(C_FLOAT) :: H_OUT_TH(*),H_OUT_PH(*),H_OUT_RR(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_OUT_RHO(*)
          INTEGER(C_INT) :: H_OUT_LMJ(*),H_OUT_NOB(*)
          REAL(C_FLOAT) :: H_CF(*),H_EXPR(*),H_EXPF(*)
          INTEGER(C_INT) :: H_LBD(*),H_IN_OFF(*),H_EDGE_SRC(*)
          INTEGER(C_INT) :: H_EDGE_UIN(*),H_EDGE_UOUT(*),H_EMIT_UIN(*)
          INTEGER(C_INT) :: H_ATY(*)
          COMPLEX(C_FLOAT_COMPLEX) :: H_DK(*),H_TLK(*),H_S1(*)
          REAL(C_DOUBLE), VALUE :: MAXGB
        END FUNCTION EDGEDP_GPU_INIT_SPARSE
        INTEGER(C_INT) FUNCTION EDGEDP_GPU_STEP_V2(KORD,WREN_RE,WREN_IM,
     &    FLUSH_ORD,H_TAU_ORD) BIND(C,NAME='edgedp_gpu_step_v2')
          USE ISO_C_BINDING, ONLY: C_INT,C_FLOAT,C_FLOAT_COMPLEX
          INTEGER(C_INT), VALUE :: KORD,FLUSH_ORD
          REAL(C_FLOAT), VALUE :: WREN_RE,WREN_IM
          COMPLEX(C_FLOAT_COMPLEX) :: H_TAU_ORD(*)
        END FUNCTION EDGEDP_GPU_STEP_V2
        SUBROUTINE EDGEDP_BUILD_CSR(NA,NL,LIST,JE,RCUT,NTOMP,IN_OFF,
     &    N_EDGES,E_SRC,E_DST,E_DX,E_DY,E_DZ,E_RR,E_TH,E_PH,E_RHO,
     &    OUT_OFF,OUT_E)
          INTEGER NA,NL,LIST(NL),JE,NTOMP,IN_OFF(NL+1),N_EDGES
          INTEGER OUT_OFF(NL+1)
          DOUBLE PRECISION RCUT
          INTEGER, ALLOCATABLE :: E_SRC(:),E_DST(:),OUT_E(:)
          REAL, ALLOCATABLE :: E_DX(:),E_DY(:),E_DZ(:),E_RR(:),
     &      E_TH(:),E_PH(:)
          COMPLEX, ALLOCATABLE :: E_RHO(:)
        END SUBROUTINE EDGEDP_BUILD_CSR
      END INTERFACE
C
      INTEGER NA,NR,NLAM,N_EDGES,MAX_DEG_IN,MAX_DEG_OUT
      INTEGER NUI,NUO,IA_EMIT,JB,LB,IB,I,J,L,JT,K,LL,M,IU,TID
      INTEGER KORD,LF,ILF,MFS,IROW,INDF,INDJ,KMAXJ,NN,IM,NU1,NU1MX
      INTEGER MU1MX,MU1G,LAM1,DEG_IN,DEG_OUT,E,E0,E1,E_EM,E_OUT,P_IDX
      INTEGER IB0,IA0,IA1,U1,LO,HI,MID,U_BLK(64),JAT
      INTEGER, ALLOCATABLE :: IN_OFF(:),OUT_OFF(:),E_SRC(:),E_DST(:)
      INTEGER, ALLOCATABLE :: OUT_E(:),E_UIN(:),E_UOUT(:),REP_I(:),
     &  REP_O(:),KLM(:),KRA(:),EMIT_EDGE(:)
      REAL, ALLOCATABLE :: E_DX(:),E_DY(:),E_DZ(:),E_RR(:),E_TH(:),
     &  E_PH(:)
      COMPLEX, ALLOCATABLE :: E_RHO(:)
      INTEGER(C_INT), ALLOCATABLE :: IN_LMJ(:),IN_NOB(:),OUT_LMJ(:),
     &  OUT_NOB(:)
      REAL(C_FLOAT), ALLOCATABLE :: IN_TH(:),IN_PH(:),IN_RR(:),
     &  OUT_TH(:),OUT_PH(:),OUT_RR(:)
      COMPLEX(C_FLOAT_COMPLEX), ALLOCATABLE :: IN_RHO(:),OUT_RHO(:)
      INTEGER(C_INT), ALLOCATABLE :: ATY_C(:),IN_OFF_C(:),E_SRC_C(:),
     &  E_UIN_C(:),E_UOUT_C(:),EMIT_UIN_C(:)
      INTEGER(C_INT) :: IATL_C,GSTAT,ORD_FLG
      COMPLEX, ALLOCATABLE :: DK(:,:),TLK(:,:),S1_C(:,:,:),TAU_ORD_ADD(:,:,:)
      COMPLEX, ALLOCATABLE :: FINU_T(:,:,:),FOUTU(:,:,:),FIN1(:,:)
      COMPLEX, ALLOCATABLE, TARGET :: SOLD_SP(:,:,:),SNEW_SP(:,:,:),
     &  STMP(:,:,:),Q_SP(:,:,:)
      COMPLEX, ALLOCATABLE :: R1A_P(:,:),HLM01_P(:,:)
      REAL, ALLOCATABLE :: RLM01_P(:,:,:)
      TYPE EDGEDP_SP_BUF
        COMPLEX, ALLOCATABLE, DIMENSION(:,:) :: WT
        COMPLEX, ALLOCATABLE, DIMENSION(:) :: FIN
        COMPLEX, ALLOCATABLE, DIMENSION(:,:,:) :: T2,FOUT
      END TYPE EDGEDP_SP_BUF
      TYPE(EDGEDP_SP_BUF), ALLOCATABLE, TARGET :: TBUF(:)
      COMPLEX, CONTIGUOUS, POINTER :: P_S2(:,:),P_FIN3(:,:,:),
     &  P_FIN2(:,:),P_FOUT(:,:),P_T2(:,:)
      COMPLEX(C_FLOAT_COMPLEX) :: TAU_ORD_DUM(1)
      LOGICAL, ALLOCATABLE :: RJ(:),RJ_NEXT(:)
      DOUBLE PRECISION, ALLOCATABLE :: CJ(:),CJ_NEXT(:)
      LOGICAL USEGPU,GPUOK,STORE,KLM_SAME,HAS_STEPPED
      REAL(C_DOUBLE) :: GPUMAXGB
      CHARACTER*8 STRENV
      CHARACTER*32 GPUGBENV
      INTEGER STRLEN,STRSTAT,GPULEN,GPUSTAT,GPU_IOS
      DOUBLE PRECISION BUDG,BTAB,EDGEDP_BUDGET,TOT,SUM_CJ,CSUM
      DOUBLE PRECISION T_GEOM,T_BOND,T_S1,T_REC
      INTEGER*8 TC0,TC1,TC2,TC3,TC4,TCR,TC_S0,TC_S1
      COMPLEX IC,ONEC,ZEROC,OVK,COEF1,CFM,EXP_F,RHO01L,WREN,WT_K
      REAL TH01L,PHI01L,THR,PHR,CMAX,SQRT2L1
      INTEGER N_REACH
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NA=PF_NAT
      NR=PF_NROW
      NLAM=PF_NLAM
      CALL SYSTEM_CLOCK(TC0,TCR)
      ALLOCATE(IN_OFF(NL+1),OUT_OFF(NL+1),EMIT_EDGE(NL))
      CALL EDGEDP_BUILD_CSR(NA,NL,LIST,JE,RCUT,NTOMP,IN_OFF,N_EDGES,
     &  E_SRC,E_DST,E_DX,E_DY,E_DZ,E_RR,E_TH,E_PH,E_RHO,OUT_OFF,OUT_E)
      IF(N_EDGES.LE.0) THEN
        CALL SYSTEM_CLOCK(TC1)
        IF(ALLOCATED(PF_GPU_LIST)) DEALLOCATE(PF_GPU_LIST)
        IF(ALLOCATED(PF_GPU_ATY)) DEALLOCATE(PF_GPU_ATY)
        ALLOCATE(PF_GPU_LIST(MAX(1,NL)),PF_GPU_ATY(MAX(1,NL)))
        IF(NL.GT.0) THEN
          PF_GPU_LIST(1:NL)=LIST(1:NL)
          PF_GPU_ATY(1:NL)=ATY(LIST(1:NL))
        ENDIF
        PF_GPU_NL=NL
        PF_GPU_KM=KM
        PF_SP_READY=.FALSE.
        PF_EDGEDP=.TRUE.
        DONE=.TRUE.
        PRINT '(A,F8.2,A,I5,A)','EDGEDP: ON (factorised) [sparse] RCUT=',
     &RCUT,' atoms ',NL,' edges 0'
        DEALLOCATE(IN_OFF,OUT_OFF,EMIT_EDGE)
        IF(ALLOCATED(E_SRC)) DEALLOCATE(E_SRC,E_DST,E_DX,E_DY,E_DZ,
     &    E_RR,E_TH,E_PH,E_RHO,OUT_E)
        RETURN
      ENDIF
      MAX_DEG_IN=0
      MAX_DEG_OUT=0
      DO JB=1,NL
        MAX_DEG_IN=MAX(MAX_DEG_IN,IN_OFF(JB+1)-IN_OFF(JB))
        MAX_DEG_OUT=MAX(MAX_DEG_OUT,OUT_OFF(JB+1)-OUT_OFF(JB))
      ENDDO
C  Distinct bonds over CSR edges O(N_EDGES)
      ALLOCATE(KLM(NA),KRA(NA),E_UIN(N_EDGES),E_UOUT(N_EDGES))
      ALLOCATE(REP_I(N_EDGES),REP_O(N_EDGES))
      KLM=0
      KRA=0
      DO IB=1,NL
        I=LIST(IB)
        KLM(I)=LMAX(ATY(I),JE)
        KRA(I)=N_RA(ATY(I))
      ENDDO
      KLM_SAME=.TRUE.
      IF(NL.GT.1) THEN
        DO IB=2,NL
          IF(KLM(LIST(IB)).NE.KLM(LIST(1))) THEN
            KLM_SAME=.FALSE.
            EXIT
          ENDIF
        ENDDO
      ENDIF
      CALL EDGEDP_UNIQ_SP(NA,NL,LIST,KLM,KRA,N_EDGES,E_SRC,E_DST,
     &  E_DX,E_DY,E_DZ,1,E_UIN,NUI,REP_I)
      IF(KLM_SAME) THEN
        NUO=NUI
        IF(NUI.GT.0) REP_O(1:NUI)=REP_I(1:NUI)
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED) PRIVATE(E)
C$OMP& SCHEDULE(STATIC)
        DO E=1,N_EDGES
          E_UOUT(E)=E_UIN(E)
        ENDDO
C$OMP END PARALLEL DO
      ELSE
        CALL EDGEDP_UNIQ_SP(NA,NL,LIST,KLM,KRA,N_EDGES,E_SRC,E_DST,
     &    E_DX,E_DY,E_DZ,2,E_UOUT,NUO,REP_O)
      ENDIF
      DEALLOCATE(KLM,KRA)
      CALL EDGEDP_REFDIR_SP(NUI,REP_I,N_EDGES,E_DX,E_DY,E_DZ,E_RR,
     &  THR,PHR,CMAX)
      DEALLOCATE(E_DX,E_DY,E_DZ)
C  DK(k,type) and TLK(k,type)
      ALLOCATE(DK(KM,N_PROT),TLK(KM,N_PROT))
      DK=ZEROC
      TLK=ZEROC
      DO JT=1,N_PROT
        DO LL=0,LMAX(JT,JE)
          DO M=-LL,LL
            DK(LL*LL+LL+M+1,JT)=FLOAT(2*LL+1)*TL(LL,1,JT,JE)/VK(JE)
            TLK(LL*LL+LL+M+1,JT)=TL(LL,1,JT,JE)
          ENDDO
        ENDDO
      ENDDO
      BTAB=8.D0*DBLE(KM)*DBLE(NLAM)*DBLE(NUI+NUO)
      BUDG=EDGEDP_BUDGET()
      STORE=BTAB.LE.BUDG
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_STREAM',STRENV,
     &STRLEN,STRSTAT)
      IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
        IF(STRENV(1:1).EQ.'1') STORE=.FALSE.
      ENDIF
      PRINT '(A,F7.2,A,I2,A,I3,A,I4,A,I9,A,2I8,A,A,A,F10.1,A,L2)',
     &'EDGEDP: SPARSE RCUT=',RCUT,' NO=',PF_NO,' NLAM=',NLAM,' K=',KM,
     &' edges ',N_EDGES,' distinct bonds in/out ',NUI,NUO,
     &' bond factors ',TRIM(MERGE('stored  ','rebuilt ',STORE)),' (',
     &BTAB/1.D6,' MB if stored) BLAS',USEBLAS
      PRINT '(A,2F8.4,A,F8.5)','EDGEDP: refdir th,ph ',THR,PHR,
     &' max|u.r| ',CMAX
      CALL SYSTEM_CLOCK(TC1)
C  Emitter edge map & S_1 on reachable edges inside RCUT
      ALLOCATE(S1_C(NR,NLAM,NL),RJ(NL),RJ_NEXT(NL),CJ(NL),CJ_NEXT(NL))
      ALLOCATE(EMIT_UIN_C(NL))
      IA_EMIT=0
      DO IB=1,NL
        IF(LIST(IB).EQ.IATL) THEN
          IA_EMIT=IB
          EXIT
        ENDIF
      ENDDO
      OVK=ONEC/VK(JE)
      CALL SYSTEM_CLOCK(TC_S0)
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,J,E,LO,HI,MID,RHO01L,TH01L,PHI01L,NN,EXP_F,COEF1,LF,
C$OMP& NU1MX,MFS,IROW,CFM,IM,NU1,MU1MX,MU1G,LAM1,SQRT2L1,RLM01_P,
C$OMP& HLM01_P)
      ALLOCATE(RLM01_P(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
      ALLOCATE(HLM01_P(0:NO_ST_M,0:NL_M-1))
C$OMP DO SCHEDULE(STATIC)
      DO JB=1,NL
        S1_C(:,:,JB)=ZEROC
        EMIT_EDGE(JB)=0
        EMIT_UIN_C(JB)=-1_C_INT
        RJ(JB)=.FALSE.
        CJ(JB)=0.D0
        IF(IA_EMIT.GT.0.AND.JB.NE.IA_EMIT) THEN
          LO=IN_OFF(JB)
          HI=IN_OFF(JB+1)-1
          DO WHILE(LO.LE.HI)
            MID=(LO+HI)/2
            IF(E_SRC(MID).EQ.IA_EMIT) THEN
              EMIT_EDGE(JB)=MID
              EXIT
            ELSEIF(E_SRC(MID).LT.IA_EMIT) THEN
              LO=MID+1
            ELSE
              HI=MID-1
            ENDIF
          ENDDO
        ENDIF
        E=EMIT_EDGE(JB)
        IF(E.GT.0) THEN
          EMIT_UIN_C(JB)=INT(E_UIN(E)-1,C_INT)
          RHO01L=E_RHO(E)
          TH01L=E_TH(E)
          PHI01L=E_PH(E)
          CALL DJMN(TH01L,RLM01_P,LF2)
          DO LF=LF1,LF2,ISTEP_LF
            SQRT2L1=SQRT(FLOAT(LF+LF+1))
            MU1MX=MIN(LF,NO)
            DO MFS=-LF,LF
              DO MU1G=-MU1MX,MU1MX
                RLM01_P(MU1G,MFS,LF)=SQRT2L1*RLM01_P(MU1G,MFS,LF)/
     &EXPF(ABS(MU1G),LF)
              ENDDO
            ENDDO
          ENDDO
          NN=NO
          IF(NO.GT.LF2) NN=LF2
          CALL POLHAN(ISPHER,NN,LF2,RHO01L,HLM01_P)
          EXP_F=CEXP(IC*PHI01L)
          COEF1=CEXP(IC*RHO01L)/E_RR(E)*OVK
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
              DO NU1=0,NU1MX
                MU1MX=MIN(LF-NU1,NO-NU1-NU1)
                DO MU1G=-MU1MX,MU1MX
                  LAM1=LBD(MU1G,NU1)
                  S1_C(IROW,LAM1,JB)=COEF1*CFM*TL(LF,1,1,JE)*
     &HLM01_P(ABS(MU1G)+NU1,LF)*RLM01_P(MU1G,MFS,LF)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
          RJ(JB)=.TRUE.
          CJ(JB)=1.D0
        ENDIF
      ENDDO
C$OMP END DO
      DEALLOCATE(RLM01_P,HLM01_P)
C$OMP END PARALLEL
      CALL SYSTEM_CLOCK(TC_S1)
C  Capture compact unique incoming/outgoing bond descriptors (O(NUI+NUO))
      ALLOCATE(IN_TH(MAX(1,NUI)),IN_PH(MAX(1,NUI)),
     &IN_RHO(MAX(1,NUI)),IN_RR(MAX(1,NUI)),IN_LMJ(MAX(1,NUI)),
     &IN_NOB(MAX(1,NUI)))
      ALLOCATE(OUT_TH(MAX(1,NUO)),OUT_PH(MAX(1,NUO)),
     &OUT_RHO(MAX(1,NUO)),OUT_RR(MAX(1,NUO)),OUT_LMJ(MAX(1,NUO)),
     &OUT_NOB(MAX(1,NUO)))
      DO IU=1,NUI
        E=REP_I(IU)
        J=LIST(E_DST(E))
        JT=ATY(J)
        IN_TH(IU)=E_TH(E)
        IN_PH(IU)=E_PH(E)
        IN_RHO(IU)=E_RHO(E)
        IN_RR(IU)=E_RR(E)
        IN_LMJ(IU)=INT(LMAX(JT,JE),C_INT)
        IN_NOB(IU)=INT(N_RA(JT),C_INT)
      ENDDO
      DO IU=1,NUO
        E=REP_O(IU)
        J=LIST(E_SRC(E))
        L=LIST(E_DST(E))
        JT=ATY(J)
        OUT_TH(IU)=E_TH(E)
        OUT_PH(IU)=E_PH(E)
        OUT_RHO(IU)=E_RHO(E)
        OUT_RR(IU)=E_RR(E)
        OUT_LMJ(IU)=INT(LMAX(JT,JE),C_INT)
        OUT_NOB(IU)=INT(N_RA(ATY(L)),C_INT)
      ENDDO
      IF(STORE) DEALLOCATE(E_TH,E_PH,E_RR,E_RHO)
C  GPU sparse fast path
      USEGPU=.FALSE.
      IF(EDGEDP_GPU_IS_BUILT().EQ.1_C_INT) THEN
        USEGPU=.TRUE.
        CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_GPU',STRENV,
     &STRLEN,STRSTAT)
        IF(STRSTAT.EQ.0.AND.STRLEN.GE.1) THEN
          IF(STRENV(1:1).EQ.'0') USEGPU=.FALSE.
        ENDIF
      ENDIF
      GPUMAXGB=0.D0
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_EDGEDP_GPU_MAXGB',
     &GPUGBENV,GPULEN,GPUSTAT)
      IF(GPUSTAT.EQ.0.AND.GPULEN.GE.1) THEN
        READ(GPUGBENV(1:GPULEN),*,IOSTAT=GPU_IOS) GPUMAXGB
        IF(GPU_IOS.NE.0) GPUMAXGB=0.D0
      ENDIF
      GPUOK=.FALSE.
      IF(STORE.AND.USEGPU) THEN
        ALLOCATE(ATY_C(NL),IN_OFF_C(NL+1),E_SRC_C(N_EDGES),
     &    E_UIN_C(N_EDGES),E_UOUT_C(N_EDGES))
        IATL_C=-1_C_INT
        DO JB=1,NL
          J=LIST(JB)
          ATY_C(JB)=INT(ATY(J)-1,C_INT)
          IF(J.EQ.IATL) IATL_C=INT(JB-1,C_INT)
          IN_OFF_C(JB)=INT(IN_OFF(JB)-1,C_INT)
        ENDDO
        IN_OFF_C(NL+1)=INT(IN_OFF(NL+1)-1,C_INT)
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED) PRIVATE(E)
C$OMP& SCHEDULE(STATIC)
        DO E=1,N_EDGES
          E_SRC_C(E)=INT(E_SRC(E)-1,C_INT)
          E_UIN_C(E)=INT(E_UIN(E)-1,C_INT)
          E_UOUT_C(E)=INT(E_UOUT(E)-1,C_INT)
        ENDDO
C$OMP END PARALLEL DO
        ORD_FLG=0_C_INT
        IF(PF_ORD_ON) ORD_FLG=1_C_INT
        GSTAT=EDGEDP_GPU_INIT_SPARSE(INT(NR,C_INT),INT(NLAM,C_INT),
     &INT(KM,C_INT),INT(LMXA,C_INT),INT(NL,C_INT),INT(N_EDGES,C_INT),
     &INT(MAX_DEG_IN,C_INT),INT(NUI,C_INT),INT(NUO,C_INT),
     &INT(N_PROT,C_INT),IATL_C,INT(ISPHER,C_INT),INT(PF_NO,C_INT),
     &ORD_FLG,INT(NL_M,C_INT),INT(NO_ST_M,C_INT),INT(N_MU_M,C_INT),
     &INT(N_NU_M,C_INT),REAL(THR,C_FLOAT),REAL(PHR,C_FLOAT),
     &IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB,
     &OUT_TH,OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,
     &OUT_NOB,CF,EXPR,EXPF,LBD,DK,TLK,IN_OFF_C,E_SRC_C,
     &E_UIN_C,E_UOUT_C,EMIT_UIN_C,ATY_C,S1_C,GPUMAXGB,INT(NDIF,C_INT))
        CALL SYSTEM_CLOCK(TC2)
        IF(GSTAT.EQ.1_C_INT) THEN
          IF(PF_ORD_ON) ALLOCATE(TAU_ORD_ADD(KM,NR,NL))
          GPUOK=.TRUE.
          DO KORD=2,NDIF
            WREN=ONEC
            IF(I_REN.GE.1) WREN=C_REN(KORD)
            TOT=0.D0
            DO JB=1,NL
              TOT=TOT+CJ(JB)*DBLE(OUT_OFF(JB+1)-OUT_OFF(JB))
            ENDDO
            DO LB=1,NL
              RJ_NEXT(LB)=.FALSE.
              CSUM=0.D0
              DO E=IN_OFF(LB),IN_OFF(LB+1)-1
                IB=E_SRC(E)
                IF(RJ(IB)) THEN
                  RJ_NEXT(LB)=.TRUE.
                  CSUM=CSUM+CJ(IB)
                ENDIF
              ENDDO
              CJ_NEXT(LB)=CSUM
            ENDDO
            PRINT '(A,I3,A,ES14.6,A,ES14.6)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',TOT
            IF(PF_ORD_ON) THEN
              GSTAT=EDGEDP_GPU_STEP_V2(INT(KORD,C_INT),
     &REAL(REAL(WREN),C_FLOAT),REAL(AIMAG(WREN),C_FLOAT),1_C_INT,
     &TAU_ORD_ADD)
            ELSE
              GSTAT=EDGEDP_GPU_STEP_V2(INT(KORD,C_INT),
     &REAL(REAL(WREN),C_FLOAT),REAL(AIMAG(WREN),C_FLOAT),0_C_INT,
     &TAU_ORD_DUM)
            ENDIF
            IF(GSTAT.NE.1_C_INT) THEN
              GPUOK=.FALSE.
              CALL EDGEDP_GPU_FREE()
              EXIT
            ENDIF
            IF(PF_ORD_ON) THEN
              DO JB=1,NL
                JAT=LIST(JB)
                KMAXJ=(LMAX(ATY(JAT),JE)+1)**2
                DO LF=LF1,LF2,ISTEP_LF
                  ILF=LF*LF+LF+1
                  DO MFS=-LF,LF
                    IROW=PF_ROWOFF(LF)+MFS+LF+1
                    INDF=ILF+MFS
                    DO INDJ=1,KMAXJ
                      PF_TAU_ORD(INDJ,INDF,JAT,KORD)=
     &PF_TAU_ORD(INDJ,INDF,JAT,KORD)+TAU_ORD_ADD(INDJ,IROW,JB)
                    ENDDO
                  ENDDO
                ENDDO
              ENDDO
            ENDIF
            RJ=RJ_NEXT
            CJ=CJ_NEXT
          ENDDO
          IF(GPUOK) THEN
            CALL EDGEDP_GPU_SYNC()
            CALL SYSTEM_CLOCK(TC4)
            IF(ALLOCATED(PF_GPU_LIST)) DEALLOCATE(PF_GPU_LIST)
            IF(ALLOCATED(PF_GPU_ATY)) DEALLOCATE(PF_GPU_ATY)
            ALLOCATE(PF_GPU_LIST(NL),PF_GPU_ATY(NL))
            PF_GPU_LIST(1:NL)=LIST(1:NL)
            PF_GPU_ATY(1:NL)=ATY(LIST(1:NL))
            PF_GPU_NL=NL
            PF_GPU_KM=KM
            PF_GPU_Q_READY=.TRUE.
            PF_EDGEDP=.TRUE.
            DONE=.TRUE.
            T_GEOM=DBLE(TC1-TC0)/TCR
            T_S1=DBLE(TC_S1-TC_S0)/TCR
            T_BOND=DBLE((TC2-TC1)-(TC_S1-TC_S0))/TCR
            IF(T_BOND.LT.0.D0) T_BOND=0.D0
            T_REC=DBLE(TC4-TC2)/TCR
            PRINT '(A,4F9.4)','EDGEDP: seconds geom,bond factors,S1,recur ',
     &T_GEOM,T_BOND,T_S1,T_REC
            PRINT '(A,I5,A,I3,A,I2,A,I3)',
     &'EDGEDP: ON (factorised) [GPU sparse], atoms ',NL,' NDIF ',NDIF,
     &' NO ',PF_NO,' NLAM ',NLAM
            IF(ALLOCATED(TAU_ORD_ADD)) DEALLOCATE(TAU_ORD_ADD)
            DEALLOCATE(ATY_C,IN_OFF_C,E_SRC_C,E_UIN_C,E_UOUT_C)
            DEALLOCATE(IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB)
            DEALLOCATE(OUT_TH,OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,OUT_NOB)
            DEALLOCATE(IN_OFF,OUT_OFF,EMIT_EDGE,E_SRC,E_DST,OUT_E,
     &        E_UIN,E_UOUT,REP_I,REP_O,DK,TLK,S1_C,RJ,RJ_NEXT,CJ,
     &        CJ_NEXT,EMIT_UIN_C)
            IF(ALLOCATED(E_TH)) DEALLOCATE(E_TH,E_PH,E_RR,E_RHO)
            RETURN
          ENDIF
          IF(ALLOCATED(TAU_ORD_ADD)) DEALLOCATE(TAU_ORD_ADD)
C         Reset RJ/CJ cleanly in case GPU stepped partway before failing
          DO JB=1,NL
            RJ(JB)=(EMIT_EDGE(JB).GT.0)
            CJ(JB)=MERGE(1.D0,0.D0,RJ(JB))
          ENDDO
        ENDIF
        DEALLOCATE(ATY_C,IN_OFF_C,E_SRC_C,E_UIN_C,E_UOUT_C)
      ENDIF
C  CPU sparse path (also handles STORE=.FALSE. streaming and GPU fallback)
      IF(STORE) THEN
        ALLOCATE(FINU_T(NLAM,KM,NUI),FOUTU(KM,NLAM,NUO))
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IU,K,FIN1)
        ALLOCATE(FIN1(NLAM,KM))
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NUI
          CALL EDGEDP_BOND(1,REAL(IN_TH(IU)),REAL(IN_PH(IU)),
     &CMPLX(IN_RHO(IU)),REAL(IN_RR(IU)),IN_LMJ(IU),IN_NOB(IU),
     &NLAM,KM,THR,PHR,FIN1)
          FINU_T(:,:,IU)=FIN1
        ENDDO
C$OMP END DO
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NUO
          CALL EDGEDP_BOND(2,REAL(OUT_TH(IU)),REAL(OUT_PH(IU)),
     &CMPLX(OUT_RHO(IU)),REAL(OUT_RR(IU)),OUT_LMJ(IU),OUT_NOB(IU),
     &NLAM,KM,THR,PHR,FIN1)
          DO K=1,KM
            FOUTU(K,:,IU)=FIN1(:,K)
          ENDDO
        ENDDO
C$OMP END DO
        DEALLOCATE(FIN1)
C$OMP END PARALLEL
      ENDIF
      CALL SYSTEM_CLOCK(TC2)
      ALLOCATE(SOLD_SP(NR,NLAM,N_EDGES),SNEW_SP(NR,NLAM,N_EDGES),
     &  Q_SP(NR,NLAM,N_EDGES))
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,E0,E1) SCHEDULE(STATIC)
      DO JB=1,NL
        E0=IN_OFF(JB)
        E1=IN_OFF(JB+1)-1
        IF(E1.GE.E0) THEN
          SOLD_SP(:,:,E0:E1)=ZEROC
          SNEW_SP(:,:,E0:E1)=ZEROC
          Q_SP(:,:,E0:E1)=ZEROC
        ENDIF
        IF(EMIT_EDGE(JB).GT.0) SOLD_SP(:,:,EMIT_EDGE(JB))=S1_C(:,:,JB)
      ENDDO
C$OMP END PARALLEL DO
      CALL SYSTEM_CLOCK(TC3)
      ALLOCATE(TBUF(0:NTOMP-1))
      IF(PF_ORD_ON) ALLOCATE(TAU_ORD_ADD(KM,NR,NL))
      HAS_STEPPED=.FALSE.
      DO KORD=2,NDIF
        HAS_STEPPED=.TRUE.
        WREN=ONEC
        IF(I_REN.GE.1) WREN=C_REN(KORD)
        TOT=0.D0
        DO JB=1,NL
          TOT=TOT+CJ(JB)*DBLE(OUT_OFF(JB+1)-OUT_OFF(JB))
        ENDDO
        DO LB=1,NL
          RJ_NEXT(LB)=.FALSE.
          CSUM=0.D0
          DO E=IN_OFF(LB),IN_OFF(LB+1)-1
            IB=E_SRC(E)
            IF(RJ(IB)) THEN
              RJ_NEXT(LB)=.TRUE.
              CSUM=CSUM+CJ(IB)
            ENDIF
          ENDDO
          CJ_NEXT(LB)=CSUM
        ENDDO
        PRINT '(A,I3,A,ES14.6,A,ES14.6)','EDGEDP: order',KORD,
     &' paths counted ',TOT,' expected ',TOT
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(TID,JB,J,JT,E0,E1,DEG_IN,DEG_OUT,E_EM,U1,IA0,IA1,P_IDX,
C$OMP& K,IROW,E_OUT,WT_K,U_BLK,P_S2,P_FIN3,P_FIN2,P_FOUT,P_T2,FIN1)
        TID=OMP_GET_THREAD_NUM()
        IF(.NOT.ALLOCATED(TBUF(TID)%WT)) THEN
          ALLOCATE(TBUF(TID)%WT(NR,KM))
          ALLOCATE(TBUF(TID)%T2(NR,NLAM,MAX(1,MAX_DEG_OUT)))
          ALLOCATE(TBUF(TID)%FOUT(KM,NLAM,MAX(1,MAX_DEG_OUT)))
        ENDIF
        IF(((.NOT.STORE).OR.(KORD.GE.3)).AND.
     &(.NOT.ALLOCATED(TBUF(TID)%FIN))) THEN
          ALLOCATE(TBUF(TID)%FIN(NLAM*MAX(1,MAX_DEG_IN)*KM))
        ENDIF
        IF(.NOT.STORE) ALLOCATE(FIN1(NLAM,KM))
C$OMP DO SCHEDULE(DYNAMIC,4)
        DO JB=1,NL
          DEG_OUT=OUT_OFF(JB+1)-OUT_OFF(JB)
          IF(DEG_OUT.LE.0) CYCLE
          J=LIST(JB)
          JT=ATY(J)
          E0=IN_OFF(JB)
          E1=IN_OFF(JB+1)-1
          DEG_IN=E1-E0+1
          IF((KORD.EQ.2.AND.EMIT_EDGE(JB).LE.0).OR.
     &(KORD.GE.3.AND.((.NOT.RJ(JB)).OR.(DEG_IN.LE.0)))) THEN
            DO P_IDX=OUT_OFF(JB),OUT_OFF(JB+1)-1
              SNEW_SP(:,:,OUT_E(P_IDX))=ZEROC
            ENDDO
            CYCLE
          ENDIF
          IF(KORD.EQ.2) THEN
            E_EM=EMIT_EDGE(JB)
            IF(STORE) THEN
              U1=E_UIN(E_EM)
              IF(USEBLAS) THEN
                CALL CGEMM('N','N',NR,KM,NLAM,ONEC,SOLD_SP(1,1,E_EM),
     &NR,FINU_T(1,1,U1),NLAM,ZEROC,TBUF(TID)%WT,NR)
              ELSE
                TBUF(TID)%WT=MATMUL(SOLD_SP(:,:,E_EM),FINU_T(:,:,U1))
              ENDIF
            ELSE
              CALL EDGEDP_BOND(1,E_TH(E_EM),E_PH(E_EM),E_RHO(E_EM),
     &E_RR(E_EM),LMAX(JT,JE),N_RA(JT),NLAM,KM,THR,PHR,FIN1)
              IF(USEBLAS) THEN
                CALL CGEMM('N','N',NR,KM,NLAM,ONEC,SOLD_SP(1,1,E_EM),
     &NR,FIN1,NLAM,ZEROC,TBUF(TID)%WT,NR)
              ELSE
                TBUF(TID)%WT=MATMUL(SOLD_SP(:,:,E_EM),FIN1)
              ENDIF
            ENDIF
          ELSE
            P_FIN3(1:NLAM,1:DEG_IN,1:KM)=>TBUF(TID)%FIN(1:NLAM*DEG_IN*KM)
            P_FIN2(1:NLAM*DEG_IN,1:KM)=>TBUF(TID)%FIN(1:NLAM*DEG_IN*KM)
            IF(STORE) THEN
              DO IA0=1,DEG_IN,64
                IA1=MIN(IA0+63,DEG_IN)
                DO P_IDX=IA0,IA1
                  U_BLK(P_IDX-IA0+1)=E_UIN(E0+P_IDX-1)
                ENDDO
                DO K=1,KM
                  DO P_IDX=IA0,IA1
                    P_FIN3(:,P_IDX,K)=FINU_T(:,K,U_BLK(P_IDX-IA0+1))
                  ENDDO
                ENDDO
              ENDDO
            ELSE
              DO P_IDX=1,DEG_IN
                E=E0+P_IDX-1
                CALL EDGEDP_BOND(1,E_TH(E),E_PH(E),E_RHO(E),E_RR(E),
     &LMAX(JT,JE),N_RA(JT),NLAM,KM,THR,PHR,FIN1)
                DO K=1,KM
                  P_FIN3(:,P_IDX,K)=FIN1(:,K)
                ENDDO
              ENDDO
            ENDIF
            IF(USEBLAS) THEN
              CALL CGEMM('N','N',NR,KM,NLAM*DEG_IN,ONEC,SOLD_SP(1,1,E0),
     &NR,P_FIN2,NLAM*DEG_IN,ZEROC,TBUF(TID)%WT,NR)
            ELSE
              P_S2(1:NR,1:NLAM*DEG_IN)=>SOLD_SP(:,:,E0:E1)
              TBUF(TID)%WT=MATMUL(P_S2,P_FIN2)
            ENDIF
          ENDIF
          IF(STORE) THEN
            DO P_IDX=1,DEG_OUT
              E_OUT=OUT_E(OUT_OFF(JB)+P_IDX-1)
              TBUF(TID)%FOUT(:,:,P_IDX)=FOUTU(:,:,E_UOUT(E_OUT))
            ENDDO
          ELSE
            DO P_IDX=1,DEG_OUT
              E_OUT=OUT_E(OUT_OFF(JB)+P_IDX-1)
              L=LIST(E_DST(E_OUT))
              CALL EDGEDP_BOND(2,E_TH(E_OUT),E_PH(E_OUT),E_RHO(E_OUT),
     &E_RR(E_OUT),LMAX(JT,JE),N_RA(ATY(L)),NLAM,KM,THR,PHR,FIN1)
              DO K=1,KM
                TBUF(TID)%FOUT(K,:,P_IDX)=FIN1(:,K)
              ENDDO
            ENDDO
          ENDIF
          DO K=1,KM
            WT_K=DK(K,JT)
            DO IROW=1,NR
              TBUF(TID)%WT(IROW,K)=TBUF(TID)%WT(IROW,K)*WT_K
            ENDDO
          ENDDO
          IF(USEBLAS) THEN
            CALL CGEMM('N','N',NR,NLAM*DEG_OUT,KM,ONEC,TBUF(TID)%WT,NR,
     &TBUF(TID)%FOUT,KM,ZEROC,TBUF(TID)%T2,NR)
          ELSE
            P_FOUT(1:KM,1:NLAM*DEG_OUT)=>TBUF(TID)%FOUT(:,:,1:DEG_OUT)
            P_T2(1:NR,1:NLAM*DEG_OUT)=>TBUF(TID)%T2(:,:,1:DEG_OUT)
            P_T2=MATMUL(TBUF(TID)%WT,P_FOUT)
          ENDIF
          DO P_IDX=1,DEG_OUT
            E_OUT=OUT_E(OUT_OFF(JB)+P_IDX-1)
            SNEW_SP(:,:,E_OUT)=TBUF(TID)%T2(:,:,P_IDX)
            Q_SP(:,:,E_OUT)=Q_SP(:,:,E_OUT)+WREN*TBUF(TID)%T2(:,:,P_IDX)
          ENDDO
        ENDDO
C$OMP END DO
        IF(.NOT.STORE) DEALLOCATE(FIN1)
C$OMP END PARALLEL
        IF(PF_ORD_ON) THEN
          CALL EDGEDP_SP_FLUSH_TO_TAU(NR,NLAM,KM,LMXA,NL,LIST,ATY,JE,
     &N_EDGES,IN_OFF,E_UOUT,NUO,OUT_TH,OUT_PH,OUT_RHO,STORE,E_TH,E_PH,
     &E_RHO,TLK,SNEW_SP,USEBLAS,NTOMP,TAU_ORD_ADD)
          DO JB=1,NL
            JAT=LIST(JB)
            KMAXJ=(LMAX(ATY(JAT),JE)+1)**2
            DO LF=LF1,LF2,ISTEP_LF
              ILF=LF*LF+LF+1
              DO MFS=-LF,LF
                IROW=PF_ROWOFF(LF)+MFS+LF+1
                INDF=ILF+MFS
                DO INDJ=1,KMAXJ
                  PF_TAU_ORD(INDJ,INDF,JAT,KORD)=
     &PF_TAU_ORD(INDJ,INDF,JAT,KORD)+TAU_ORD_ADD(INDJ,IROW,JB)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF
        CALL MOVE_ALLOC(SOLD_SP,STMP)
        CALL MOVE_ALLOC(SNEW_SP,SOLD_SP)
        CALL MOVE_ALLOC(STMP,SNEW_SP)
        RJ=RJ_NEXT
        CJ=CJ_NEXT
      ENDDO
      IF(ALLOCATED(TAU_ORD_ADD)) DEALLOCATE(TAU_ORD_ADD)
      DEALLOCATE(TBUF,SOLD_SP,SNEW_SP)
      IF(ALLOCATED(FINU_T)) DEALLOCATE(FINU_T)
      IF(ALLOCATED(FOUTU)) DEALLOCATE(FOUTU)
      IF(ALLOCATED(PF_SP_TAU_ADD)) DEALLOCATE(PF_SP_TAU_ADD)
      IF(ALLOCATED(PF_GPU_LIST)) DEALLOCATE(PF_GPU_LIST)
      IF(ALLOCATED(PF_GPU_ATY)) DEALLOCATE(PF_GPU_ATY)
      ALLOCATE(PF_GPU_LIST(NL),PF_GPU_ATY(NL))
      PF_GPU_LIST(1:NL)=LIST(1:NL)
      PF_GPU_ATY(1:NL)=ATY(LIST(1:NL))
      PF_GPU_NL=NL
      PF_GPU_KM=KM
      IF(HAS_STEPPED) THEN
        ALLOCATE(PF_SP_TAU_ADD(KM,NR,NL))
        CALL EDGEDP_SP_FLUSH_TO_TAU(NR,NLAM,KM,LMXA,NL,LIST,ATY,JE,
     &N_EDGES,IN_OFF,E_UOUT,NUO,OUT_TH,OUT_PH,OUT_RHO,STORE,E_TH,E_PH,
     &E_RHO,TLK,Q_SP,USEBLAS,NTOMP,PF_SP_TAU_ADD)
        PF_SP_READY=.TRUE.
      ELSE
        PF_SP_READY=.FALSE.
      ENDIF
      CALL SYSTEM_CLOCK(TC4)
      PF_EDGEDP=.TRUE.
      DONE=.TRUE.
      T_GEOM=DBLE(TC1-TC0)/TCR
      T_S1=DBLE(TC_S1-TC_S0)/TCR
      T_BOND=DBLE((TC2-TC1)-(TC_S1-TC_S0))/TCR
      IF(T_BOND.LT.0.D0) T_BOND=0.D0
      T_REC=DBLE(TC4-TC2)/TCR
      PRINT '(A,4F9.4)','EDGEDP: seconds geom,bond factors,S1,recur ',
     &T_GEOM,T_BOND,T_S1,T_REC
      PRINT '(A,I5,A,I3,A,I2,A,I3)',
     &'EDGEDP: ON (factorised) [CPU sparse], atoms ',NL,' NDIF ',NDIF,
     &' NO ',PF_NO,' NLAM ',NLAM
      DEALLOCATE(Q_SP,IN_TH,IN_PH,IN_RHO,IN_RR,IN_LMJ,IN_NOB)
      DEALLOCATE(OUT_TH,OUT_PH,OUT_RHO,OUT_RR,OUT_LMJ,OUT_NOB)
      DEALLOCATE(IN_OFF,OUT_OFF,EMIT_EDGE,E_SRC,E_DST,OUT_E,E_UIN,
     &  E_UOUT,REP_I,REP_O,DK,TLK,S1_C,RJ,RJ_NEXT,CJ,CJ_NEXT,EMIT_UIN_C)
      IF(ALLOCATED(E_TH)) DEALLOCATE(E_TH,E_PH,E_RR,E_RHO)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_BUILD_CSR(NA,NL,LIST,JE,RCUT,NTOMP,IN_OFF,
     &N_EDGES,E_SRC,E_DST,E_DX,E_DY,E_DZ,E_RR,E_TH,E_PH,E_RHO,OUT_OFF,
     &OUT_E)
C  O(N + M) spatial linked-cell neighbor graph within RCUT (Angstrom).
      USE COOR_MOD, ONLY: SYM_AT
      USE TRANS_MOD, ONLY: VK
      USE OMP_LIB
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NL),JE,NTOMP,IN_OFF(NL+1),N_EDGES,OUT_OFF(NL+1)
      DOUBLE PRECISION RCUT
      INTEGER, ALLOCATABLE :: E_SRC(:),E_DST(:),OUT_E(:)
      REAL, ALLOCATABLE :: E_DX(:),E_DY(:),E_DZ(:),E_RR(:),E_TH(:),
     &  E_PH(:)
      COMPLEX, ALLOCATABLE :: E_RHO(:)
      INTEGER, ALLOCATABLE :: HEAD(:,:,:),NEXT(:),CX(:),CY(:),CZ(:)
      INTEGER, ALLOCATABLE :: DEG_IN(:),DEG_OUT(:),CUR_OUT(:)
      INTEGER IA,IB,JB,I,J,NX,NY,NZ,IX,IY,IZ,JX,JY,JZ,E,CNT,INC,K,P,S_E
      INTEGER*8 NCELLS
      REAL XMIN,XMAX,YMIN,YMAX,ZMIN,ZMAX,X,Y,Z,H,DX,DY,DZ,RR,CTROIS1,PHIJK
      REAL XJ,YJ,ZJ,T_DX,T_DY,T_DZ,T_RR,T_TH,T_PH
      COMPLEX COMPL1,IC,ZEROC,T_RHO
      DOUBLE PRECISION RC2,RSQ
      INTEGER T_SRC
C
      IC=(0.,1.)
      ZEROC=(0.,0.)
      N_EDGES=0
      IN_OFF=1
      OUT_OFF=1
      IF(NL.LE.1.OR.RCUT.LE.0.D0) THEN
        ALLOCATE(E_SRC(1),E_DST(1),E_DX(1),E_DY(1),E_DZ(1),E_RR(1),
     &    E_TH(1),E_PH(1),E_RHO(1),OUT_E(1))
        RETURN
      ENDIF
      I=LIST(1)
      XMIN=SYM_AT(1,I)
      XMAX=XMIN
      YMIN=SYM_AT(2,I)
      YMAX=YMIN
      ZMIN=SYM_AT(3,I)
      ZMAX=ZMIN
      DO IA=2,NL
        I=LIST(IA)
        X=SYM_AT(1,I)
        Y=SYM_AT(2,I)
        Z=SYM_AT(3,I)
        IF(X.LT.XMIN) XMIN=X
        IF(X.GT.XMAX) XMAX=X
        IF(Y.LT.YMIN) YMIN=Y
        IF(Y.GT.YMAX) YMAX=Y
        IF(Z.LT.ZMIN) ZMIN=Z
        IF(Z.GT.ZMAX) ZMAX=Z
      ENDDO
      H=MAX(REAL(RCUT),1.E-2)
      DO
        NX=MAX(1,INT((XMAX-XMIN)/H)+1)
        NY=MAX(1,INT((YMAX-YMIN)/H)+1)
        NZ=MAX(1,INT((ZMAX-ZMIN)/H)+1)
        NCELLS=INT(NX,8)*INT(NY,8)*INT(NZ,8)
        IF(NCELLS.LE.1000000_8) EXIT
        H=H*1.5
      ENDDO
      ALLOCATE(HEAD(NX,NY,NZ),NEXT(NL),CX(NL),CY(NL),CZ(NL),DEG_IN(NL))
      HEAD=0
      NEXT=0
      DO IA=1,NL
        I=LIST(IA)
        IX=MIN(NX,MAX(1,INT((SYM_AT(1,I)-XMIN)/H)+1))
        IY=MIN(NY,MAX(1,INT((SYM_AT(2,I)-YMIN)/H)+1))
        IZ=MIN(NZ,MAX(1,INT((SYM_AT(3,I)-ZMIN)/H)+1))
        CX(IA)=IX
        CY(IA)=IY
        CZ(IA)=IZ
        NEXT(IA)=HEAD(IX,IY,IZ)
        HEAD(IX,IY,IZ)=IA
      ENDDO
      RC2=RCUT*RCUT
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,J,XJ,YJ,ZJ,IX,IY,IZ,JX,JY,JZ,IB,I,DX,DY,DZ,RSQ,CNT)
C$OMP& SCHEDULE(DYNAMIC,8)
      DO JB=1,NL
        J=LIST(JB)
        XJ=SYM_AT(1,J)
        YJ=SYM_AT(2,J)
        ZJ=SYM_AT(3,J)
        IX=CX(JB)
        IY=CY(JB)
        IZ=CZ(JB)
        CNT=0
        DO JZ=MAX(1,IZ-1),MIN(NZ,IZ+1)
          DO JY=MAX(1,IY-1),MIN(NY,IY+1)
            DO JX=MAX(1,IX-1),MIN(NX,IX+1)
              IB=HEAD(JX,JY,JZ)
              DO WHILE(IB.GT.0)
                IF(IB.NE.JB) THEN
                  I=LIST(IB)
                  DX=XJ-SYM_AT(1,I)
                  DY=YJ-SYM_AT(2,I)
                  DZ=ZJ-SYM_AT(3,I)
                  RSQ=DBLE(DX)*DBLE(DX)+DBLE(DY)*DBLE(DY)+
     &DBLE(DZ)*DBLE(DZ)
                  IF(RSQ.LE.RC2) CNT=CNT+1
                ENDIF
                IB=NEXT(IB)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        DEG_IN(JB)=CNT
      ENDDO
C$OMP END PARALLEL DO
      IN_OFF(1)=1
      DO JB=1,NL
        IN_OFF(JB+1)=IN_OFF(JB)+DEG_IN(JB)
      ENDDO
      N_EDGES=IN_OFF(NL+1)-1
      DEALLOCATE(DEG_IN)
      IF(N_EDGES.LE.0) THEN
        DEALLOCATE(HEAD,NEXT,CX,CY,CZ)
        ALLOCATE(E_SRC(1),E_DST(1),E_DX(1),E_DY(1),E_DZ(1),E_RR(1),
     &    E_TH(1),E_PH(1),E_RHO(1),OUT_E(1))
        RETURN
      ENDIF
      ALLOCATE(E_SRC(N_EDGES),E_DST(N_EDGES),E_DX(N_EDGES),
     &  E_DY(N_EDGES),E_DZ(N_EDGES),E_RR(N_EDGES),E_TH(N_EDGES),
     &  E_PH(N_EDGES),E_RHO(N_EDGES))
C$OMP PARALLEL DO NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,J,XJ,YJ,ZJ,IX,IY,IZ,JX,JY,JZ,IB,I,DX,DY,DZ,RSQ,RR,
C$OMP& CTROIS1,COMPL1,PHIJK,E,S_E,CNT,INC,K,P,T_SRC,T_DX,T_DY,T_DZ,
C$OMP& T_RR,T_TH,T_PH,T_RHO) SCHEDULE(DYNAMIC,8)
      DO JB=1,NL
        J=LIST(JB)
        XJ=SYM_AT(1,J)
        YJ=SYM_AT(2,J)
        ZJ=SYM_AT(3,J)
        IX=CX(JB)
        IY=CY(JB)
        IZ=CZ(JB)
        S_E=IN_OFF(JB)
        E=S_E
        DO JZ=MAX(1,IZ-1),MIN(NZ,IZ+1)
          DO JY=MAX(1,IY-1),MIN(NY,IY+1)
            DO JX=MAX(1,IX-1),MIN(NX,IX+1)
              IB=HEAD(JX,JY,JZ)
              DO WHILE(IB.GT.0)
                IF(IB.NE.JB) THEN
                  I=LIST(IB)
                  DX=XJ-SYM_AT(1,I)
                  DY=YJ-SYM_AT(2,I)
                  DZ=ZJ-SYM_AT(3,I)
                  RSQ=DBLE(DX)*DBLE(DX)+DBLE(DY)*DBLE(DY)+
     &DBLE(DZ)*DBLE(DZ)
                  IF(RSQ.LE.RC2) THEN
                    RR=REAL(SQRT(RSQ))
                    E_SRC(E)=IB
                    E_DST(E)=JB
                    E_DX(E)=DX
                    E_DY(E)=DY
                    E_DZ(E)=DZ
                    E_RR(E)=RR
                    E_RHO(E)=VK(JE)*RR
                    CTROIS1=DZ/RR
                    IF(CTROIS1.GT.1.) THEN
                      CTROIS1=1.
                    ELSEIF(CTROIS1.LT.-1.) THEN
                      CTROIS1=-1.
                    ENDIF
                    E_TH(E)=ACOS(CTROIS1)
                    COMPL1=DX+IC*DY
                    CALL ARCSIN(COMPL1,CTROIS1,PHIJK)
                    E_PH(E)=PHIJK
                    E=E+1
                  ENDIF
                ENDIF
                IB=NEXT(IB)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        CNT=E-S_E
        IF(CNT.GT.1) THEN
C         Shellsort local CSR slice by E_SRC (0-based offsets P, K)
          INC=1
          DO WHILE(INC.LE.CNT/9)
            INC=3*INC+1
          ENDDO
          DO WHILE(INC.GT.0)
            DO K=INC,CNT-1
              T_SRC=E_SRC(S_E+K)
              T_DX=E_DX(S_E+K)
              T_DY=E_DY(S_E+K)
              T_DZ=E_DZ(S_E+K)
              T_RR=E_RR(S_E+K)
              T_TH=E_TH(S_E+K)
              T_PH=E_PH(S_E+K)
              T_RHO=E_RHO(S_E+K)
              P=K
              DO WHILE(P.GE.INC)
                IF(E_SRC(S_E+P-INC).LE.T_SRC) EXIT
                E_SRC(S_E+P)=E_SRC(S_E+P-INC)
                E_DX(S_E+P)=E_DX(S_E+P-INC)
                E_DY(S_E+P)=E_DY(S_E+P-INC)
                E_DZ(S_E+P)=E_DZ(S_E+P-INC)
                E_RR(S_E+P)=E_RR(S_E+P-INC)
                E_TH(S_E+P)=E_TH(S_E+P-INC)
                E_PH(S_E+P)=E_PH(S_E+P-INC)
                E_RHO(S_E+P)=E_RHO(S_E+P-INC)
                P=P-INC
              ENDDO
              E_SRC(S_E+P)=T_SRC
              E_DX(S_E+P)=T_DX
              E_DY(S_E+P)=T_DY
              E_DZ(S_E+P)=T_DZ
              E_RR(S_E+P)=T_RR
              E_TH(S_E+P)=T_TH
              E_PH(S_E+P)=T_PH
              E_RHO(S_E+P)=T_RHO
            ENDDO
            INC=INC/3
          ENDDO
        ENDIF
      ENDDO
C$OMP END PARALLEL DO
      DEALLOCATE(HEAD,NEXT,CX,CY,CZ)
      ALLOCATE(DEG_OUT(NL),CUR_OUT(NL),OUT_E(N_EDGES))
      DEG_OUT=0
      DO E=1,N_EDGES
        DEG_OUT(E_SRC(E))=DEG_OUT(E_SRC(E))+1
      ENDDO
      OUT_OFF(1)=1
      DO IB=1,NL
        OUT_OFF(IB+1)=OUT_OFF(IB)+DEG_OUT(IB)
        CUR_OUT(IB)=OUT_OFF(IB)
      ENDDO
      DO E=1,N_EDGES
        IB=E_SRC(E)
        OUT_E(CUR_OUT(IB))=E
        CUR_OUT(IB)=CUR_OUT(IB)+1
      ENDDO
      DEALLOCATE(DEG_OUT,CUR_OUT)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_UNIQ_SP(NA,NL,LIST,KLM,KRA,N_EDGES,E_SRC,
     &E_DST,E_DX,E_DY,E_DZ,MODE,E_U,NU,REP_E)
C  O(N_EDGES) distinct bonds for sparse graph.
      IMPLICIT NONE
      INTEGER NA,NL,LIST(NL),KLM(NA),KRA(NA),N_EDGES,E_SRC(N_EDGES)
      INTEGER E_DST(N_EDGES),MODE,E_U(N_EDGES),NU,REP_E(N_EDGES)
      REAL E_DX(N_EDGES),E_DY(N_EDGES),E_DZ(N_EDGES)
      INTEGER, ALLOCATABLE, DIMENSION(:,:) :: HTAB,NHTAB
      INTEGER*8 TS,TMAX,NTS,MASK,NMASK,H,H2,IH
      INTEGER E,A,B,KX,KY,KZ,T1,T2
      TS=1024_8
      TMAX=2_8*INT(N_EDGES,8)
      DO WHILE(TS.LT.TMAX.AND.TS.LT.131072_8)
        TS=TS*2_8
      ENDDO
      MASK=TS-1_8
      ALLOCATE(HTAB(6,0:TS-1))
      HTAB=0
      E_U=0
      NU=0
      DO E=1,N_EDGES
        A=LIST(E_SRC(E))
        B=LIST(E_DST(E))
        KX=NINT(E_DX(E)*1.E4)
        KY=NINT(E_DY(E)*1.E4)
        KZ=NINT(E_DZ(E)*1.E4)
        IF(MODE.EQ.1) THEN
          T1=KLM(B)
          T2=KRA(B)
        ELSE
          T1=KLM(A)
          T2=KRA(B)
        ENDIF
        H=IAND(INT(KX,8)*73856093_8+INT(KY,8)*19349663_8+
     &INT(KZ,8)*83492791_8+INT(T1,8)*1000003_8+INT(T2,8)*7919_8,MASK)
        DO
          IF(HTAB(6,H).EQ.0) THEN
            NU=NU+1
            HTAB(1,H)=KX
            HTAB(2,H)=KY
            HTAB(3,H)=KZ
            HTAB(4,H)=T1
            HTAB(5,H)=T2
            HTAB(6,H)=NU
            REP_E(NU)=E
            E_U(E)=NU
            IF(2_8*INT(NU,8).GE.TS) THEN
              NTS=TS*2_8
              NMASK=NTS-1_8
              ALLOCATE(NHTAB(6,0:NTS-1))
              NHTAB=0
              DO IH=0_8,TS-1_8
                IF(HTAB(6,IH).NE.0) THEN
                  H2=IAND(INT(HTAB(1,IH),8)*73856093_8+
     &INT(HTAB(2,IH),8)*19349663_8+INT(HTAB(3,IH),8)*83492791_8+
     &INT(HTAB(4,IH),8)*1000003_8+INT(HTAB(5,IH),8)*7919_8,NMASK)
                  DO
                    IF(NHTAB(6,H2).EQ.0) THEN
                      NHTAB(:,H2)=HTAB(:,IH)
                      EXIT
                    ENDIF
                    H2=IAND(H2+1_8,NMASK)
                  ENDDO
                ENDIF
              ENDDO
              CALL MOVE_ALLOC(NHTAB,HTAB)
              TS=NTS
              MASK=NMASK
            ENDIF
            EXIT
          ELSEIF(HTAB(1,H).EQ.KX.AND.HTAB(2,H).EQ.KY.AND.
     &HTAB(3,H).EQ.KZ.AND.HTAB(4,H).EQ.T1.AND.HTAB(5,H).EQ.T2) THEN
            E_U(E)=HTAB(6,H)
            EXIT
          ENDIF
          H=IAND(H+1_8,MASK)
        ENDDO
      ENDDO
      DEALLOCATE(HTAB)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_REFDIR_SP(NUI,REP_I,N_EDGES,E_DX,E_DY,E_DZ,
     &E_RR,THR,PHR,CMAX)
C  O(NUI) reference direction selector for sparse bonds.
      USE OMP_LIB
      IMPLICIT NONE
      INTEGER NUI,N_EDGES,REP_I(N_EDGES)
      REAL E_DX(N_EDGES),E_DY(N_EDGES),E_DZ(N_EDGES),E_RR(N_EDGES)
      REAL THR,PHR,CMAX
      INTEGER KC,IU,E
      REAL THC,PHC,ZC,UX,UY,UZ,CM,D,BEST
      THR=1.2345
      PHR=0.5678
      CMAX=0.
      IF(NUI.LE.0) RETURN
      BEST=2.
      DO KC=1,16
        IF(KC.EQ.1) THEN
          THC=1.2345
          PHC=0.5678
        ELSE
          ZC=1.0-(FLOAT(KC-1)-0.5)/16.0
          THC=ACOS(ZC)
          PHC=MOD(FLOAT(KC-1)*2.3999632,6.2831853)
        ENDIF
        UX=SIN(THC)*COS(PHC)
        UY=SIN(THC)*SIN(PHC)
        UZ=COS(THC)
        CM=0.
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(IU,E,D)
C$OMP& REDUCTION(MAX:CM) SCHEDULE(STATIC)
        DO IU=1,NUI
          E=REP_I(IU)
          IF(E_RR(E).GT.1.E-6) THEN
            D=ABS((E_DX(E)*UX+E_DY(E)*UY+E_DZ(E)*UZ)/E_RR(E))
            IF(D.GT.CM) CM=D
          ENDIF
        ENDDO
C$OMP END PARALLEL DO
        IF(CM.LT.BEST) THEN
          BEST=CM
          THR=THC
          PHR=PHC
        ENDIF
      ENDDO
      CMAX=BEST
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_SP_FLUSH_TO_TAU(NR,NLAM,KM,LMXA,NL,LIST,ATY,JE,
     &N_EDGES,IN_OFF,E_UOUT,NUO,OUT_TH,OUT_PH,OUT_RHO,STORE,E_TH,E_PH,
     &E_RHO,TLK,Q_SP,USEBLAS,NTOMP,TAU_ADD)
C  Blocked CGEMM flush of sparse Q_SP(NR,NLAM,N_EDGES) -> TAU_ADD(KM,NR,NL).
      USE DIM_MOD, ONLY: NL_M,NO_ST_M
      USE APPROX_MOD, ONLY: ISPHER,NO
      USE EXPFAC_MOD, ONLY: EXPF
      USE LINLBD_MOD, ONLY: LBD
      USE TRANS_MOD, ONLY: LMAX
      USE RA_MOD, ONLY: N_RA
      USE OMP_LIB
      USE ISO_C_BINDING, ONLY: C_FLOAT,C_FLOAT_COMPLEX
      IMPLICIT NONE
      INTEGER NR,NLAM,KM,LMXA,NL,LIST(NL),ATY(*),JE,N_EDGES,IN_OFF(NL+1)
      INTEGER E_UOUT(N_EDGES),NUO
      REAL(C_FLOAT) OUT_TH(*),OUT_PH(*)
      COMPLEX(C_FLOAT_COMPLEX) OUT_RHO(*)
      LOGICAL STORE,USEBLAS
      REAL E_TH(*),E_PH(*)
      COMPLEX E_RHO(*)
      COMPLEX TLK(KM,*),Q_SP(NR,NLAM,N_EDGES),TAU_ADD(KM,NR,NL)
      INTEGER NTOMP,IU,JB,J,JT,LMJ,KMJ,E0,E1,DEG_IN,B_K,IB0,NB_CUR
      INTEGER K,IROW,E,KDIM,MAX_DEG
      COMPLEX ONEC,ZEROC,BETA,TLJ
      COMPLEX, ALLOCATABLE :: MFL_SP(:,:,:),MFL_1(:,:)
      COMPLEX, ALLOCATABLE, TARGET :: MFL_K(:)
      COMPLEX, CONTIGUOUS, POINTER :: P_MFL(:,:,:)
      COMPLEX, ALLOCATABLE :: TAU_J(:,:),HLMIJ(:,:),EJ(:)
      REAL, ALLOCATABLE :: RLMIJ(:,:,:)
      DATA ONEC /(1.,0.)/, ZEROC /(0.,0.)/
C
      ALLOCATE(MFL_SP(NLAM,KM,MAX(1,MERGE(NUO,1,STORE))))
      IF(STORE) THEN
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(IU,RLMIJ,HLMIJ,EJ)
        ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
        ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M))
C$OMP DO SCHEDULE(DYNAMIC,16)
        DO IU=1,NUO
          CALL EDGEDP_BUILD_MFL_U(REAL(OUT_TH(IU)),REAL(OUT_PH(IU)),
     &CMPLX(OUT_RHO(IU)),LMXA,NO,NLAM,KM,ISPHER,
     &RLMIJ,HLMIJ,EJ,MFL_SP(1,1,IU))
        ENDDO
C$OMP END DO
        DEALLOCATE(RLMIJ,HLMIJ,EJ)
C$OMP END PARALLEL
      ENDIF
      MAX_DEG=0
      DO JB=1,NL
        MAX_DEG=MAX(MAX_DEG,IN_OFF(JB+1)-IN_OFF(JB))
      ENDDO
      B_K=MIN(MAX(1,MAX_DEG),256)
C$OMP PARALLEL NUM_THREADS(NTOMP) DEFAULT(SHARED)
C$OMP& PRIVATE(JB,J,JT,LMJ,KMJ,E0,E1,DEG_IN,IB0,NB_CUR,BETA,K,IU,E,
C$OMP& KDIM,IROW,TLJ,MFL_K,P_MFL,TAU_J,MFL_1,RLMIJ,HLMIJ,EJ)
      ALLOCATE(MFL_K(NLAM*B_K*KM),TAU_J(NR,KM))
      IF(.NOT.STORE) THEN
        ALLOCATE(MFL_1(NLAM,KM),EJ(-NL_M:NL_M))
        ALLOCATE(RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1))
        ALLOCATE(HLMIJ(0:NO_ST_M,0:NL_M-1))
      ENDIF
C$OMP DO SCHEDULE(DYNAMIC,1)
      DO JB=1,NL
        J=LIST(JB)
        JT=ATY(J)
        LMJ=LMAX(JT,JE)
        KMJ=(LMJ+1)**2
        E0=IN_OFF(JB)
        E1=IN_OFF(JB+1)-1
        DEG_IN=E1-E0+1
        IF(DEG_IN.LE.0) THEN
          TAU_ADD(1:KM,1:NR,JB)=ZEROC
          CYCLE
        ENDIF
        DO IB0=1,DEG_IN,B_K
          NB_CUR=MIN(B_K,DEG_IN-IB0+1)
          BETA=MERGE(ZEROC,ONEC,IB0.EQ.1)
          P_MFL(1:NLAM,1:NB_CUR,1:KMJ)=>MFL_K(1:NLAM*NB_CUR*KMJ)
          IF(STORE) THEN
            DO IU=1,NB_CUR
              E=E_UOUT(E0+IB0+IU-2)
              DO K=1,KMJ
                P_MFL(:,IU,K)=MFL_SP(:,K,E)
              ENDDO
            ENDDO
          ELSE
            DO IU=1,NB_CUR
              E=E0+IB0+IU-2
              CALL EDGEDP_BUILD_MFL_U(E_TH(E),E_PH(E),E_RHO(E),
     &LMXA,NO,NLAM,KM,ISPHER,RLMIJ,HLMIJ,EJ,MFL_1)
              DO K=1,KMJ
                P_MFL(:,IU,K)=MFL_1(:,K)
              ENDDO
            ENDDO
          ENDIF
          KDIM=NLAM*NB_CUR
          IF(USEBLAS) THEN
            CALL CGEMM('N','N',NR,KMJ,KDIM,ONEC,Q_SP(1,1,E0+IB0-1),
     &NR,P_MFL,KDIM,BETA,TAU_J,NR)
          ELSE
            IF(BETA.EQ.ZEROC) TAU_J(1:NR,1:KMJ)=ZEROC
            DO K=1,KMJ
              DO IU=1,NB_CUR
                E=E0+IB0+IU-2
                DO IROW=1,NR
                  TAU_J(IROW,K)=TAU_J(IROW,K)+SUM(Q_SP(IROW,:,E)*
     &P_MFL(:,IU,K))
                ENDDO
              ENDDO
            ENDDO
          ENDIF
        ENDDO
        TAU_ADD(1:KM,1:NR,JB)=ZEROC
        DO K=1,KMJ
          TLJ=TLK(K,JT)
          DO IROW=1,NR
            TAU_ADD(K,IROW,JB)=TLJ*TAU_J(IROW,K)
          ENDDO
        ENDDO
      ENDDO
C$OMP END DO
      DEALLOCATE(MFL_K,TAU_J)
      IF(.NOT.STORE) DEALLOCATE(MFL_1,EJ,RLMIJ,HLMIJ)
C$OMP END PARALLEL
      DEALLOCATE(MFL_SP)
      RETURN
      END
C
C=======================================================================
C
      SUBROUTINE EDGEDP_BUILD_MFL_U(THIJ,PHIIJ,RHOIJ,LMJ,PF_NO,NLAM_P,
     &KM_U,ISPHER_P,RLMIJ,HLMIJ,EJ,MFL_U)
C  Build detector flush matrix MFL_U(NLAM_P, KM_U) matching LBD layout.
      USE DIM_MOD, ONLY: NL_M,NO_ST_M
      USE EXPFAC_MOD, ONLY: EXPF
      USE LINLBD_MOD, ONLY: LBD
      IMPLICIT NONE
      REAL THIJ,PHIIJ,RLMIJ(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
      COMPLEX RHOIJ,HLMIJ(0:NO_ST_M,0:NL_M-1),EJ(-NL_M:NL_M)
      COMPLEX MFL_U(NLAM_P,KM_U)
      INTEGER LMJ,PF_NO,NLAM_P,KM_U,ISPHER_P
      INTEGER MJ,LJ,ILJ,NUJMX,NUJ,MUJMX,MUJ2,LAMJ,MJS,KMJ
      REAL PI,S2L1
      COMPLEX EXP_J,ONEC,ZEROC,PREF
      DATA PI /3.141593/, ONEC /(1.,0.)/, ZEROC /(0.,0.)/
      KMJ=(LMJ+1)**2
      EXP_J=CEXP((0.,-1.)*(PHIIJ-PI))
      EJ(0)=ONEC
      DO MJ=1,LMJ
        EJ(MJ)=EJ(MJ-1)*EXP_J
        EJ(-MJ)=CONJG(EJ(MJ))
      ENDDO
      CALL DJMN(-THIJ,RLMIJ,LMJ)
      CALL POLHAN(ISPHER_P,PF_NO,LMJ,RHOIJ,HLMIJ)
      MFL_U(1:NLAM_P,1:KMJ)=ZEROC
      DO LJ=0,LMJ
        ILJ=LJ*LJ+LJ+1
        S2L1=SQRT(FLOAT(LJ+LJ+1))
        NUJMX=MIN(LJ,PF_NO/2)
        DO NUJ=0,NUJMX
          MUJMX=MIN(LJ,PF_NO-NUJ-NUJ)
          DO MUJ2=-MUJMX,MUJMX
            LAMJ=LBD(MUJ2,NUJ)
            PREF=HLMIJ(NUJ,LJ)*(S2L1*EXPF(ABS(MUJ2),LJ))
            DO MJS=-LJ,LJ
              MFL_U(LAMJ,ILJ+MJS)=EJ(MJS)*PREF*RLMIJ(MUJ2,MJS,LJ)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
