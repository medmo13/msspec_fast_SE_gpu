C
C=======================================================================
C
      SUBROUTINE INV_MAT_MS(JE,TAU)
C
C   This subroutine stores the multiple scattering matrix and computes 
C     the scattering path operator TAU^{j 0} exactly, without explicitely 
C     using the inverse matrix.
C
C                           (Photoelectron case)
C
C                                         Last modified : 28 Mar 2007
C
      USE DIM_MOD
C
      USE COOR_MOD
      USE INIT_L_MOD
      USE TRANS_MOD
      USE PED_GPU_ASSEMBLY_MOD
      USE ISO_C_BINDING, ONLY: C_LOC

C      PARAMETER(NLTWO=2*NL_M)
C
      COMPLEX*16, TARGET :: SM(LINMAX*NATCLU_M,LINMAX*NATCLU_M)
      COMPLEX*16, TARGET :: YPAIR(0:2*NL_M,-2*NL_M:2*NL_M,NATCLU_M)
      COMPLEX*16, TARGET :: HPAIR(0:2*NL_M,NATCLU_M)
      COMPLEX*16 IN(LINMAX*NATCLU_M,LINMAX)
      COMPLEX*16 SUM_L,ONEC,IC,ZEROC
      COMPLEX*16 TLJ,TLK,EXPKJ
      COMPLEX*16 IC_POWER(0:2*NL_M)
C
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
C
      REAL*8 PI
      REAL*8, TARGET :: ATTPAIR(NATCLU_M)
      REAL*8, TARGET :: GNT_TMP(0:N_GAUNT)
      REAL*8 XKJ,YKJ,ZKJ,RKJ,ZDKJ,KRKJ
      REAL*8, ALLOCATABLE, TARGET :: GNT_CACHE(:,:,:)
      REAL*8, ALLOCATABLE, TARGET :: GPU_GNT_CACHE(:,:,:)
      REAL*8, POINTER :: GNT(:)
C
      INTEGER IPIV(LINMAX*NATCLU_M)
      INTEGER MSSPEC_GPU_ZGESV,IGPU
      INTEGER GNT_CACHE_OFFSET(N_PROT),GNT_CACHE_STAT
      INTEGER GNT_CACHE_ENV_STAT
      INTEGER GPU_ASSEMBLY_ENV_STAT,GPU_ASSEMBLY_ACTIVE
      INTEGER GPU_ASSEMBLED,GPU_ASSEMBLY_USED,MATRIX_BASIS
      INTEGER COLUMN_BASIS,ROW_INDEX,COLUMN_INDEX,FIRST_COLUMN
      INTEGER GPU_CACHE_STAT,GPU_MAX_L,GPU_LK,GPU_MK,GPU_LJ,GPU_MJ
      INTEGER GPU_GAUNT_LIMIT
      INTEGER, TARGET :: GPU_ROW_ATOM(LINMAX*NATCLU_M)
      INTEGER, TARGET :: GPU_ROW_L(LINMAX*NATCLU_M)
      INTEGER, TARGET :: GPU_ROW_M(LINMAX*NATCLU_M)
      INTEGER, TARGET :: GPU_ROW_GNTCOL(LINMAX*NATCLU_M)
      INTEGER, TARGET :: GPU_COL_L((NL_M+1)*(NL_M+1))
      INTEGER, TARGET :: GPU_COL_M((NL_M+1)*(NL_M+1))
      INTEGER, TARGET :: GPU_COL_IND((NL_M+1)*(NL_M+1))
      INTEGER*8 STAGE_CLOCK_RATE
      INTEGER MAX_LOCAL_BASIS,TOTAL_LOCAL_BASIS,LOCAL_BASIS
      INTEGER GNT_COLUMN
      COMPLEX*16, TARGET :: GPU_ROW_TLK(LINMAX*NATCLU_M)
      INTEGER L_POWER
      INTEGER*8 GNT_CACHE_BYTES
      INTEGER*8 GPU_GNT_CACHE_BYTES
      INTEGER*8 STAGE_ASSEMBLY_START,STAGE_ASSEMBLY_END
      INTEGER*8 STAGE_SOLVE_START,STAGE_SOLVE_END
      INTEGER*8 STAGE_TAU_START,STAGE_END
      INTEGER*8 PAIR_PREP_START,PAIR_PREP_END
      INTEGER*8 GPU_BRIDGE_START,GPU_BRIDGE_END
      LOGICAL USE_GNT_CACHE
      LOGICAL PHASE_TIMING
      TYPE(PED_GPU_ASSEMBLY_REQUEST) GPU_REQUEST
C
      CHARACTER*1 CH
      CHARACTER*8 GNT_CACHE_SETTING
      CHARACTER*8 GPU_ASSEMBLY_SETTING
      CHARACTER*8 GPU_DEBUG_SETTING
      CHARACTER*8 PHASE_TIMING_SETTING
      REAL*8 ASSEMBLY_SECONDS,SOLVE_SECONDS,TAU_SECONDS
      REAL*8 PAIR_PREP_SECONDS,GPU_BRIDGE_SECONDS
C
      DATA PI /3.1415926535898D0/
C
      IF(LAST_LAPACK_INFO.NE.0) THEN
        TAU=(0.0,0.0)
        RETURN
      ENDIF
      ONEC=(1.D0,0.D0)
      IC=(0.D0,1.D0)
      ZEROC=(0.D0,0.D0)
      IBESS=3
      CH='N'
      PHASE_TIMING=.FALSE.
      PHASE_TIMING_SETTING='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_PHASE_TIMING',
     1                              PHASE_TIMING_SETTING,
     2                              STATUS=GNT_CACHE_ENV_STAT)
      IF(PHASE_TIMING_SETTING.EQ.'1') PHASE_TIMING=.TRUE.
      IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT_RATE=STAGE_CLOCK_RATE)
        CALL SYSTEM_CLOCK(COUNT=STAGE_ASSEMBLY_START)
      ENDIF
      PAIR_PREP_SECONDS=0.D0
      GPU_BRIDGE_SECONDS=0.D0
      GPU_ASSEMBLY_SETTING='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GPU_ASSEMBLY',
     1                              GPU_ASSEMBLY_SETTING,
     2                              STATUS=GPU_ASSEMBLY_ENV_STAT)
      GPU_ASSEMBLY_ACTIVE=0
      IF(GPU_ASSEMBLY_SETTING.EQ.'1') GPU_ASSEMBLY_ACTIVE=1
C
C  Construction of the multiple scattering matrix MS = (I-GoT). 
C    Elements are stored using a linear index LINJ representing 
C    (J,LJ)
C
      MAX_LOCAL_BASIS=0
      TOTAL_LOCAL_BASIS=0
      MATRIX_BASIS=0
      DO KTYP=1,N_PROT
        LMK=LMAX(KTYP,JE)
        LOCAL_BASIS=(LMK+1)*(LMK+1)
        MATRIX_BASIS=MATRIX_BASIS+NATYP(KTYP)*LOCAL_BASIS
        GNT_CACHE_OFFSET(KTYP)=TOTAL_LOCAL_BASIS
        TOTAL_LOCAL_BASIS=TOTAL_LOCAL_BASIS+LOCAL_BASIS
        MAX_LOCAL_BASIS=MAX(MAX_LOCAL_BASIS,LOCAL_BASIS)
      ENDDO
      GNT_CACHE_BYTES=8_8*(N_GAUNT+1)*MAX_LOCAL_BASIS*
     1                TOTAL_LOCAL_BASIS
C     i**L has only four exact values. Precompute them to avoid a complex
C     integer-power runtime call for every matrix element and angular term.
      DO L_POWER=0,2*NL_M
        IF(MOD(L_POWER,4).EQ.0) THEN
          IC_POWER(L_POWER)=ONEC
        ELSE IF(MOD(L_POWER,4).EQ.1) THEN
          IC_POWER(L_POWER)=IC
        ELSE IF(MOD(L_POWER,4).EQ.2) THEN
          IC_POWER(L_POWER)=-ONEC
        ELSE
          IC_POWER(L_POWER)=-IC
        ENDIF
      ENDDO
C     The cache is opt-in; set MSSPEC_GAUNT_CACHE=1 to enable it.
      USE_GNT_CACHE=.FALSE.
      GNT_CACHE_SETTING='0'
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GAUNT_CACHE',
     1                              GNT_CACHE_SETTING,
     2                              STATUS=GNT_CACHE_ENV_STAT)
      IF(GNT_CACHE_ENV_STAT.EQ.1) GNT_CACHE_SETTING='0'
      IF(GNT_CACHE_SETTING.EQ.'1'.AND.
     1   GNT_CACHE_BYTES.LE.268435456_8) THEN
        ALLOCATE(GNT_CACHE(0:N_GAUNT,MAX_LOCAL_BASIS,
     1                     TOTAL_LOCAL_BASIS),STAT=GNT_CACHE_STAT)
        IF(GNT_CACHE_STAT.EQ.0) USE_GNT_CACHE=.TRUE.
      ENDIF
      GPU_ASSEMBLY_ACTIVE=0
      IF(GPU_ASSEMBLY_SETTING.EQ.'1') THEN
        GPU_MAX_L=0
        DO KTYP=1,N_PROT
          GPU_MAX_L=MAX(GPU_MAX_L,LMAX(KTYP,JE))
        ENDDO
C       Assembly reads only l <= lk+lj <= 2*GPU_MAX_L.
        GPU_GAUNT_LIMIT=2*GPU_MAX_L
        GPU_GNT_CACHE_BYTES=8_8*(GPU_GAUNT_LIMIT+1)*MAX_LOCAL_BASIS*
     1                      MAX_LOCAL_BASIS
        IF(GPU_GNT_CACHE_BYTES.LE.268435456_8) THEN
          ALLOCATE(GPU_GNT_CACHE(0:GPU_GAUNT_LIMIT,MAX_LOCAL_BASIS,
     1                           MAX_LOCAL_BASIS),STAT=GPU_CACHE_STAT)
          IF(GPU_CACHE_STAT.EQ.0) THEN
            DO GPU_LK=0,GPU_MAX_L
              DO GPU_MK=-GPU_LK,GPU_LK
                INDK=GPU_LK*GPU_LK+GPU_LK+GPU_MK+1
                DO GPU_LJ=0,GPU_MAX_L
                  DO GPU_MJ=-GPU_LJ,GPU_LJ
                    INDJ=GPU_LJ*GPU_LJ+GPU_LJ+GPU_MJ+1
                    GNT_TMP=0.D0
                    CALL GAUNT2(GPU_LK,GPU_MK,GPU_LJ,GPU_MJ,
     1                          GNT_TMP)
                    GPU_GNT_CACHE(0:GPU_GAUNT_LIMIT,INDJ,INDK)=
     1                GNT_TMP(0:GPU_GAUNT_LIMIT)
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            GPU_ASSEMBLY_ACTIVE=1
          ENDIF
        ENDIF
      ENDIF
C     Build row descriptors once; the GPU kernel reuses them for each atom.
      IF(GPU_ASSEMBLY_ACTIVE.EQ.1.AND.
     1   MATRIX_BASIS.LE.LINMAX*NATCLU_M) THEN
        ROW_INDEX=0
        DO KTYP=1,N_PROT
          NBTYPK=NATYP(KTYP)
          LMK=LMAX(KTYP,JE)
          DO KNUM=1,NBTYPK
            KATL=NCORR(KNUM,KTYP)
            DO LK=0,LMK
              ILK=LK*LK+LK+1
              TLK=DCMPLX(TL(LK,1,KTYP,JE))
              DO MK=-LK,LK
                INDK=ILK+MK
                ROW_INDEX=ROW_INDEX+1
                GPU_ROW_ATOM(ROW_INDEX)=KATL
                GPU_ROW_L(ROW_INDEX)=LK
                GPU_ROW_M(ROW_INDEX)=MK
                GPU_ROW_GNTCOL(ROW_INDEX)=INDK
                GPU_ROW_TLK(ROW_INDEX)=TLK
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        IF(ROW_INDEX.NE.MATRIX_BASIS) THEN
            GPU_ASSEMBLY_ACTIVE=0
          GPU_DEBUG_SETTING='0'
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GPU_DEBUG',
     1                                  GPU_DEBUG_SETTING)
          IF(GPU_DEBUG_SETTING.EQ.'1') THEN
            WRITE(6,*) 'GPU assembly fallback: row count mismatch,',
     1                  ROW_INDEX,MATRIX_BASIS
          ENDIF
        ENDIF
      ELSE
        GPU_ASSEMBLY_ACTIVE=0
        IF(GPU_ASSEMBLY_SETTING.EQ.'1') THEN
          GPU_DEBUG_SETTING='0'
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GPU_DEBUG',
     1                                  GPU_DEBUG_SETTING)
          IF(GPU_DEBUG_SETTING.EQ.'1') THEN
            WRITE(6,*) 'GPU assembly fallback: descriptor bounds,',
     1                  ' basis=',MATRIX_BASIS,' leading dimension=',
     2                  LINMAX*NATCLU_M
          ENDIF
        ENDIF
      ENDIF
C
      GPU_ASSEMBLY_USED=0
      JTYP_BASE=0
      DO JTYP=1,N_PROT
        NBTYPJ=NATYP(JTYP)
        LMJ=LMAX(JTYP,JE)
        IF(USE_GNT_CACHE) THEN
          DO KTYP=1,N_PROT
            LMK=LMAX(KTYP,JE)
            DO LK=0,LMK
              DO MK=-LK,LK
                INDK=LK*LK+LK+MK+1
                GNT_COLUMN=GNT_CACHE_OFFSET(KTYP)+INDK
                DO LJ=0,LMJ
                  DO MJ=-LJ,LJ
                    INDJ=LJ*LJ+LJ+MJ+1
                    GNT_TMP=0.D0
                    CALL GAUNT2(LK,MK,LJ,MJ,GNT_TMP)
                    GNT_CACHE(0:N_GAUNT,INDJ,GNT_COLUMN)=GNT_TMP
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF
C$OMP PARALLEL DO DEFAULT(SHARED) IF(GPU_ASSEMBLY_ACTIVE.EQ.0)
C$OMP& PRIVATE(JATL,XJ,YJ,ZJ,LJ,ILJ,TLJ,MJ,INDJ,JLIN,KLIN,
C$OMP& KTYP,NBTYPK,LMK,KNUM,KATL,XKJ,YKJ,ZKJ,RKJ,KRKJ,
C$OMP& EXPKJ,ZDKJ,ILK,LK,LMINJ,LMAXJ,TLK,MK,INDK,
C$OMP& GNT,GNT_TMP,M,SUM_L,YPAIR,HPAIR,ATTPAIR,
C$OMP& GPU_ASSEMBLED,COLUMN_BASIS,COLUMN_INDEX,FIRST_COLUMN,
C$OMP& GPU_REQUEST)
        DO JNUM=1,NBTYPJ
          JATL=NCORR(JNUM,JTYP)
          XJ=SYM_AT(1,JATL)
          YJ=SYM_AT(2,JATL)
          ZJ=SYM_AT(3,JATL)
C
C         These pair functions depend on the atom pair, not on LJ or MJ.
C         Cache each pair while retaining matrix column order.
          IF(PHASE_TIMING.AND.GPU_ASSEMBLY_ACTIVE.EQ.1)
     1      CALL SYSTEM_CLOCK(COUNT=PAIR_PREP_START)
          DO KTYP=1,N_PROT
            NBTYPK=NATYP(KTYP)
            LMK=LMAX(KTYP,JE)
            DO KNUM=1,NBTYPK
              KATL=NCORR(KNUM,KTYP)
              IF(KATL.NE.JATL) THEN
                XKJ=DBLE(SYM_AT(1,KATL)-XJ)
                YKJ=DBLE(SYM_AT(2,KATL)-YJ)
                ZKJ=DBLE(SYM_AT(3,KATL)-ZJ)
                RKJ=DSQRT(XKJ*XKJ+YKJ*YKJ+ZKJ*ZKJ)
                KRKJ=DBLE(VK(JE))*RKJ
                ATTPAIR(KATL)=DEXP(-DIMAG(DCMPLX(VK(JE)))*RKJ)
                EXPKJ=(XKJ+IC*YKJ)/RKJ
                ZDKJ=ZKJ/RKJ
                CALL SPH_HAR2(2*NL_M,ZDKJ,EXPKJ,
     1                       YPAIR(0,-2*NL_M,KATL),LMJ+LMK)
                CALL BESPHE2(LMJ+LMK+1,IBESS,KRKJ,
     1                       HPAIR(0,KATL))
              ENDIF
            ENDDO
          ENDDO
          IF(PHASE_TIMING.AND.GPU_ASSEMBLY_ACTIVE.EQ.1) THEN
            CALL SYSTEM_CLOCK(COUNT=PAIR_PREP_END)
            PAIR_PREP_SECONDS=PAIR_PREP_SECONDS+
     1        DBLE(PAIR_PREP_END-PAIR_PREP_START)/
     2        DBLE(STAGE_CLOCK_RATE)
          ENDIF
C
          GPU_ASSEMBLED=0
          COLUMN_BASIS=(LMJ+1)*(LMJ+1)
          IF(GPU_ASSEMBLY_ACTIVE.EQ.1) THEN
            COLUMN_INDEX=0
            DO LJ=0,LMJ
              ILJ=LJ*LJ+LJ+1
              DO MJ=-LJ,LJ
                COLUMN_INDEX=COLUMN_INDEX+1
                GPU_COL_L(COLUMN_INDEX)=LJ
                GPU_COL_M(COLUMN_INDEX)=MJ
                GPU_COL_IND(COLUMN_INDEX)=ILJ+MJ
              ENDDO
            ENDDO
            FIRST_COLUMN=JTYP_BASE+(JNUM-1)*COLUMN_BASIS+1
            GPU_REQUEST%N=MATRIX_BASIS
            GPU_REQUEST%NCOLS=COLUMN_BASIS
            GPU_REQUEST%LDA=LINMAX*NATCLU_M
            GPU_REQUEST%FIRSTCOL=FIRST_COLUMN
            GPU_REQUEST%NL=NL_M
            GPU_REQUEST%NGAUNT=GPU_GAUNT_LIMIT
            GPU_REQUEST%MAXLOCAL=MAX_LOCAL_BASIS
            GPU_REQUEST%TOTALLOCAL=MAX_LOCAL_BASIS
            GPU_REQUEST%NATOMS=NATCLU_M
            GPU_REQUEST%ABSORBER=JATL
            GPU_REQUEST%ROW_ATOM=C_LOC(GPU_ROW_ATOM(1))
            GPU_REQUEST%ROW_L=C_LOC(GPU_ROW_L(1))
            GPU_REQUEST%ROW_M=C_LOC(GPU_ROW_M(1))
            GPU_REQUEST%ROW_GNTCOL=C_LOC(GPU_ROW_GNTCOL(1))
            GPU_REQUEST%ROW_TLK=C_LOC(GPU_ROW_TLK(1))
            GPU_REQUEST%COL_L=C_LOC(GPU_COL_L(1))
            GPU_REQUEST%COL_M=C_LOC(GPU_COL_M(1))
            GPU_REQUEST%COL_IND=C_LOC(GPU_COL_IND(1))
            GPU_REQUEST%YPAIR=C_LOC(YPAIR(0,-2*NL_M,1))
            GPU_REQUEST%HPAIR=C_LOC(HPAIR(0,1))
            GPU_REQUEST%ATTPAIR=C_LOC(ATTPAIR(1))
            GPU_REQUEST%GNT_CACHE=C_LOC(GPU_GNT_CACHE(0,1,1))
            GPU_REQUEST%SM=C_LOC(SM(1,1))
            IF(PHASE_TIMING)
     1        CALL SYSTEM_CLOCK(COUNT=GPU_BRIDGE_START)
            GPU_ASSEMBLED=PED_GPU_ASSEMBLE_COLUMNS(GPU_REQUEST)
            IF(PHASE_TIMING) THEN
              CALL SYSTEM_CLOCK(COUNT=GPU_BRIDGE_END)
              GPU_BRIDGE_SECONDS=GPU_BRIDGE_SECONDS+
     1          DBLE(GPU_BRIDGE_END-GPU_BRIDGE_START)/
     2          DBLE(STAGE_CLOCK_RATE)
            ENDIF
            IF(GPU_ASSEMBLED.EQ.1) THEN
              GPU_ASSEMBLY_USED=1
            ELSE
              GPU_ASSEMBLY_ACTIVE=0
            ENDIF
          ENDIF
          IF(GPU_ASSEMBLED.EQ.1) THEN
            IF(JTYP.EQ.1) THEN
              DO COLUMN_INDEX=1,COLUMN_BASIS
                FIRST_COLUMN=JTYP_BASE+(JNUM-1)*COLUMN_BASIS+
     1                       COLUMN_INDEX
                DO KLIN=1,MATRIX_BASIS
                  IN(KLIN,FIRST_COLUMN)=ZEROC
                ENDDO
                IN(FIRST_COLUMN,FIRST_COLUMN)=ONEC
              ENDDO
            ENDIF
          ELSE
          DO LJ=0,LMJ
            ILJ=LJ*LJ+LJ+1
            TLJ=DCMPLX(TL(LJ,1,JTYP,JE))
            DO MJ=-LJ,LJ
              INDJ=ILJ+MJ
              JLIN=JTYP_BASE+(JNUM-1)*(LMJ+1)*(LMJ+1)+
     1             LJ*LJ+LJ+MJ+1
C
              KLIN=0
              DO KTYP=1,N_PROT
                NBTYPK=NATYP(KTYP)
                LMK=LMAX(KTYP,JE)
                DO KNUM=1,NBTYPK
                  KATL=NCORR(KNUM,KTYP)
                  DO LK=0,LMK
                    ILK=LK*LK+LK+1
                    LMINJ=ABS(LK-LJ)
                    LMAXJ=LK+LJ
                    TLK=DCMPLX(TL(LK,1,KTYP,JE))
                    DO MK=-LK,LK
                      INDK=ILK+MK
                      KLIN=KLIN+1
                      SM(KLIN,JLIN)=ZEROC
                      SUM_L=ZEROC
                      IF(KATL.NE.JATL) THEN
                        IF(USE_GNT_CACHE) THEN
                          GNT=>GNT_CACHE(0:N_GAUNT,INDJ,
     1                         GNT_CACHE_OFFSET(KTYP)+INDK)
                        ELSE
                          GNT=>GNT_TMP
                          GNT=0.D0
                          CALL GAUNT2(LK,MK,LJ,MJ,GNT)
                        ENDIF
C
                        DO L=LMINJ,LMAXJ,2
                          M=MJ-MK
                          IF(ABS(M).LE.L) THEN
                            SUM_L=SUM_L+IC_POWER(L)*HPAIR(L,KATL)*
     1                           YPAIR(L,M,KATL)*GNT(L)
                          ENDIF
                        ENDDO
                        SUM_L=SUM_L*ATTPAIR(KATL)*4.D0*PI*IC
                      ELSE
                        SUM_L=ZEROC
                      ENDIF
C
                      IF(KLIN.EQ.JLIN) THEN
                         SM(KLIN,JLIN)=ONEC-TLK*SUM_L
                         IF(JTYP.EQ.1) THEN
                            IN(KLIN,JLIN)=ONEC
                         ENDIF
                      ELSE
                         SM(KLIN,JLIN)=-TLK*SUM_L
                         IF(JTYP.EQ.1) THEN
                            IN(KLIN,JLIN)=ZEROC
                         ENDIF
                      ENDIF
C
                    ENDDO
                  ENDDO
C
                ENDDO
              ENDDO
C
            ENDDO
          ENDDO
          ENDIF
C
        ENDDO
C$OMP END PARALLEL DO
        JTYP_BASE=JTYP_BASE+NBTYPJ*(LMJ+1)*(LMJ+1)
      ENDDO
      IF(GPU_ASSEMBLY_USED.EQ.1) CALL PED_GPU_ASSEMBLY_END()
      IF(USE_GNT_CACHE) DEALLOCATE(GNT_CACHE)
      IF(ALLOCATED(GPU_GNT_CACHE)) DEALLOCATE(GPU_GNT_CACHE)
C      JLIN is the active multiple-scattering basis size.
      JLIN=JTYP_BASE
C
C   Only absorber channels through LF2 are stored and consumed in TAU.
C   The corresponding identity RHS columns are the contiguous first block.
C   Limit the solve width to that required prefix (retaining column order).
      LW2=(MIN(LMAX(1,JE),MAX(0,LF2))+1)**2
      IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT=STAGE_ASSEMBLY_END)
        CALL SYSTEM_CLOCK(COUNT=STAGE_SOLVE_START)
      ENDIF
C
C   Partial inversion of the multiple scattering matrix MS and 
C     multiplication by T : the LAPACK subroutine performing 
C
C                          A * x = b
C
C     is used where b is the block column corresponding to 
C     the absorber 0 in the identity matrix. x is then TAU^{j 0}.
C
      IGPU=MSSPEC_GPU_ZGESV(JLIN,LW2,SM,LINMAX*NATCLU_M,
     1                      IN,LINMAX*NATCLU_M,INFO1)
      LAST_GPU_STATUS=MIN(LAST_GPU_STATUS,IGPU)
      IF(IGPU.NE.1) THEN
        IF(GPU_ASSEMBLY_USED.EQ.1) THEN
          GPU_CACHE_STAT=PED_GPU_ASSEMBLY_MATERIALIZE(
     1      C_LOC(SM(1,1)),JLIN,LINMAX*NATCLU_M)
          IF(GPU_CACHE_STAT.NE.1) THEN
            WRITE(6,*) 'GPU copy-back failed; cannot fall back to CPU'
            LAST_LAPACK_INFO=-1001
            TAU=(0.0,0.0)
            RETURN
          ENDIF
        ENDIF
        CALL ZGETRF(JLIN,JLIN,SM,LINMAX*NATCLU_M,IPIV,INFO1)
        IF(INFO1.EQ.0) THEN
          CALL ZGETRS(CH,JLIN,LW2,SM,LINMAX*NATCLU_M,IPIV,
     1                IN,LINMAX*NATCLU_M,INFO)
          INFO1=INFO
        ENDIF
      ENDIF
      IF(INFO1.NE.0) THEN
         WRITE(6,*) '     --->  INFO1 =',INFO1
         LAST_LAPACK_INFO=INFO1
         TAU=(0.0,0.0)
         RETURN
      ENDIF
      IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT=STAGE_SOLVE_END)
        CALL SYSTEM_CLOCK(COUNT=STAGE_TAU_START)
      ENDIF
C
C   Storage of the Tau matrix
C
      JLIN=0
      DO JTYP=1,N_PROT
        NBTYPJ=NATYP(JTYP)
        LMJ=LMAX(JTYP,JE) 
        DO JNUM=1,NBTYPJ
          JATL=NCORR(JNUM,JTYP)
C         TAU is formed only from columns at absorber atom 1.
C         Advance over other site blocks while preserving global JLIN.
          IF(JATL.NE.1) THEN
            JLIN=JLIN+(LMJ+1)*(LMJ+1)
            CYCLE
          ENDIF
C
          DO LJ=0,LMJ
            ILJ=LJ*LJ+LJ+1
C           Skip unused absorber channels but retain column numbering.
            IF(LJ.GT.LF2) THEN
              JLIN=JLIN+2*LJ+1
              CYCLE
            ENDIF
            TLJ=DCMPLX(TL(LJ,1,JTYP,JE))
            DO MJ=-LJ,LJ
              INDJ=ILJ+MJ
              JLIN=JLIN+1
C
              KLIN=0
              DO KTYP=1,N_PROT
                NBTYPK=NATYP(KTYP)
                LMK=LMAX(KTYP,JE)
                DO KNUM=1,NBTYPK
                  KATL=NCORR(KNUM,KTYP)
C
                  DO LK=0,LMK
                    ILK=LK*LK+LK+1
                    DO MK=-LK,LK
                      INDK=ILK+MK
                      KLIN=KLIN+1
                      TAU(INDK,INDJ,KATL)=CMPLX(IN(KLIN,JLIN)*TLJ)
                    ENDDO
                  ENDDO
C
                ENDDO
              ENDDO
C
            ENDDO
          ENDDO
C
        ENDDO
      ENDDO
C
      IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT=STAGE_END)
        ASSEMBLY_SECONDS=DBLE(STAGE_ASSEMBLY_END-
     1                        STAGE_ASSEMBLY_START)
        SOLVE_SECONDS=DBLE(STAGE_SOLVE_END-STAGE_SOLVE_START)
        TAU_SECONDS=DBLE(STAGE_END-STAGE_TAU_START)
        ASSEMBLY_SECONDS=ASSEMBLY_SECONDS/DBLE(STAGE_CLOCK_RATE)
        SOLVE_SECONDS=SOLVE_SECONDS/DBLE(STAGE_CLOCK_RATE)
        TAU_SECONDS=TAU_SECONDS/DBLE(STAGE_CLOCK_RATE)
        WRITE(6,100) JE,ASSEMBLY_SECONDS,SOLVE_SECONDS,TAU_SECONDS,
     1               PAIR_PREP_SECONDS,GPU_BRIDGE_SECONDS
      ENDIF
C
      RETURN
C
  100 FORMAT('MSSPEC_PHASE JE=',I0,' assembly_s=',F9.3,
     1       ' solve_s=',F9.3,' tau_s=',F9.3,
     2       ' pair_prep_s=',F9.3,' gpu_bridge_s=',F9.3)
      END
