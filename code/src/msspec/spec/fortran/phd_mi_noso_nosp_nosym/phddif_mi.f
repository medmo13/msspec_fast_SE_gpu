C
C=======================================================================
C
      SUBROUTINE PHDDIF_MI(NPLAN,VAL,ZEM,IPHA,NAT2,COORD,NATYP,RHOK,
     1                     NATCLU,NFICHLEC,JFICH,NP)
C
C   This subroutine computes the PhD formula in the spin-independent case
C        from a non spin-orbit resolved initial core state LI.
C
C   Alternatively, it can compute the PhD amplitude for the APECS process.
C
C   The calculation is performed using a matrix inversion for the 
C           expression of the scattering path operator
C
C   The matrix inversion is performed using the LAPACK inversion 
C          routines for a general complex matrix
C
C                                        Last modified : 10 Jan 2016
C
      USE DIM_MOD
C
      USE ALGORITHM_MOD
      USE AMPLI_MOD
      USE APPROX_MOD
      USE COOR_MOD, NTCLU => NATCLU, NTP => NATYP
      USE DEBWAL_MOD
      USE DIRECT_MOD, RTHETA => RTHEXT
      USE EXTREM_MOD
      USE FIXSCAN_MOD
      USE INFILES_MOD
      USE INUNITS_MOD
      USE INIT_L_MOD
      USE INIT_J_MOD
      USE LIMAMA_MOD
      USE MOYEN_MOD
      USE OUTFILES_MOD
      USE OUTUNITS_MOD
      USE PARCAL_MOD
      USE RESEAU_MOD
      USE SPIN_MOD
      USE TESTPB_MOD
      USE TESTS_MOD
      USE TRANS_MOD
      USE TYPCAL_MOD
      USE TYPEM_MOD
      USE TYPEXP_MOD
      USE VALIN_MOD
      USE VALIN_AV_MOD
      USE VALFIN_MOD
      USE OMP_LIB, ONLY: OMP_GET_MAX_THREADS
      USE PED_GPU_ASSEMBLY_MOD, ONLY: PED_GPU_SCATTER_UPLOAD_TAU,
     1 PED_GPU_SCATTER_CONFIGURE_STATIC,
     2 PED_GPU_SCATTER_DIRECTION,PED_GPU_SCATTER_END
C
      REAL LUM(3),AXE(3),EPS(3),DIRLUM(3),E_PH(NE_M)
C
      COMPLEX IC,ONEC,ZEROC,COEF,PW(0:NDIF_M),DELTA
      COMPLEX TLT(0:NT_M,4,NATM,NE_M),RHOMI
      COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
      COMPLEX YLMR(0:NL_M,-NL_M:NL_M),MATRIX(3,2)
      COMPLEX YLMR_CACHE(0:NL_M,-NL_M:NL_M,NATM)
      COMPLEX YLME(0:NL_M,-NL_M:NL_M)
      COMPLEX R2,MLFLI(2,-LI_M:LI_M,3,2,3)
      COMPLEX SJDIR_1,SJDIR_2,SJDIF_1,SJDIF_2
      COMPLEX RHOK(NE_M,NATM,0:18,5,NSPIN2_M),RD
      COMPLEX SLJDIF,ATT_M,ATT_CACHE(NATCLU_M)
      COMPLEX MLIL0(2,-LI_M:LI_M,6),SLF_1,SLF_2
      COMPLEX GPU_SCATTER_OUTPUT(2,-LI_M:LI_M)
      COMPLEX SL0DIF,SMJDIF
      COMPLEX SLF_MI_CACHE(2,-LI_M:LI_M)
      COMPLEX SJDIF_MI_CACHE(2,-LI_M:LI_M)
      LOGICAL PHASE_TIMING
      CHARACTER*8 PHASE_TIMING_SETTING
      CHARACTER*8 OMP_DIAGNOSTIC_SETTING,GEOM_CACHE_SETTING
      CHARACTER*8 OMP_MI_SETTING
      CHARACTER*8 GPU_SCATTER_SETTING
      CHARACTER*8 CPU_SCATTER_HOIST_SETTING
      INTEGER PHASE_ENV_STATUS,MII
      INTEGER*8 PHASE_START,PHASE_END,PHASE_RATE
      INTEGER*8 PHASE_TICK,PHASE_NOW,PHASE_DIR_START
      INTEGER*8 PHASE_PRECOMP_START
      INTEGER*8 PHASE_CPU_HOIST_START
      INTEGER*8 PHASE_SCATTER_START,PHASE_HARMONIC_START
      INTEGER*8 PHASE_DIRECTION_COUNT
      REAL*8 PHASE_CALL_SECONDS,PHASE_DIRECTION_SECONDS
      REAL*8 PHASE_DIRECT_SECONDS,PHASE_SCATTER_SECONDS
      REAL*8 PHASE_MI_POST_SECONDS,PHASE_HARMONIC_SECONDS
      REAL*8 PHASE_PRECOMP_SECONDS
      REAL*8 PHASE_GPU_SCATTER_SECONDS
      REAL*8 PHASE_CPU_HOIST_SECONDS
      REAL, ALLOCATABLE :: DIR_SRDIR_1(:),DIR_SRDIF_1(:)
      REAL, ALLOCATABLE :: DIR_SRDIR_2(:),DIR_SRDIF_2(:)
      REAL, ALLOCATABLE :: GEOM_X(:),GEOM_Y(:),GEOM_Z(:)
      REAL, ALLOCATABLE :: GEOM_R(:),GEOM_SURF(:)
      CHARACTER*128, ALLOCATABLE :: AMP_RECORD_1(:,:),AMP_RECORD_2(:,:)
      INTEGER PARALLEL_ALLOC_STATUS
      INTEGER GPU_SCATTER_STATUS,N_SCATTER_ATOMS
      INTEGER SCATTER_ATOM_TYPE(NATCLU_M)
      INTEGER SCATTER_ATOM_LMAX(NATCLU_M)
      INTEGER SCATTER_ATOM_ORDER(NATCLU_M)
      INTEGER AMP_RECORD_LENGTH
      LOGICAL PARALLEL_DIRECTIONS,PARALLEL_MI
      LOGICAL GPU_SCATTER_ACTIVE
      LOGICAL CPU_SCATTER_HOIST_ACTIVE
      LOGICAL CPU_SCATTER_HOIST_DIAG_PRINTED
      LOGICAL OMP_DIAGNOSTIC_PRINTED,GEOMETRY_CACHE_ACTIVE
C
      DIMENSION VAL(NATCLU_M),NATYP(NATM),DIRPOL(3,2)
      DIMENSION EMET(3),R_L(9),COORD(3,NATCLU_M)
      DIMENSION R(NDIF_M),XR(NDIF_M),YR(NDIF_M),ZR(NDIF_M)
      DIMENSION JPOS(NDIF_M,3),JPA(NDIF_M)
C
      CHARACTER*7 STAT
      CHARACTER*13 OUTDATA1,OUTDATA2
      CHARACTER*24 OUTFILE
      CHARACTER*24 AMPFILE
C
      DATA PI,PIS180,CONV /3.141593,0.017453,0.512314/
      DATA FINSTRUC,CVECT,SMALL /0.007297,1.0,0.0001/
C     Optional wall-clock breakdown for scan-region profiling.
      PHASE_TIMING=.FALSE.
      PHASE_TIMING_SETTING='0'
      OMP_DIAGNOSTIC_SETTING='0'
      OMP_MI_SETTING='0'
      GPU_SCATTER_SETTING='0'
      CPU_SCATTER_HOIST_SETTING='0'
      GPU_SCATTER_ACTIVE=.FALSE.
      CPU_SCATTER_HOIST_ACTIVE=.FALSE.
      CPU_SCATTER_HOIST_DIAG_PRINTED=.FALSE.
      GEOM_CACHE_SETTING='0'
      OMP_DIAGNOSTIC_PRINTED=.FALSE.
      PARALLEL_MI=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_OMP_MI',OMP_MI_SETTING)
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GPU_SCATTER',
     1                              GPU_SCATTER_SETTING)
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_CPU_SCATTER_HOIST',
     1                              CPU_SCATTER_HOIST_SETTING)
      GEOMETRY_CACHE_ACTIVE=.FALSE.
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_GEOMETRY_CACHE',
     1                              GEOM_CACHE_SETTING)
      IF(GEOM_CACHE_SETTING.EQ.'1') THEN
        ALLOCATE(GEOM_X(NATCLU_M),GEOM_Y(NATCLU_M),
     1           GEOM_Z(NATCLU_M),GEOM_R(NATCLU_M),
     2           GEOM_SURF(NATCLU_M),STAT=PARALLEL_ALLOC_STATUS)
        GEOMETRY_CACHE_ACTIVE=PARALLEL_ALLOC_STATUS.EQ.0
      ENDIF
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_OMP_DIAGNOSTIC',
     1                              OMP_DIAGNOSTIC_SETTING)
      CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_PHASE_TIMING',
     1                              PHASE_TIMING_SETTING,
     2                              STATUS=PHASE_ENV_STATUS)
      IF(PHASE_TIMING_SETTING.EQ.'1') PHASE_TIMING=.TRUE.
      IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT_RATE=PHASE_RATE)
        CALL SYSTEM_CLOCK(COUNT=PHASE_START)
        PHASE_CALL_SECONDS=0.D0
        PHASE_DIRECTION_SECONDS=0.D0
        PHASE_DIRECT_SECONDS=0.D0
        PHASE_SCATTER_SECONDS=0.D0
        PHASE_MI_POST_SECONDS=0.D0
        PHASE_HARMONIC_SECONDS=0.D0
        PHASE_PRECOMP_SECONDS=0.D0
        PHASE_GPU_SCATTER_SECONDS=0.D0
        PHASE_CPU_HOIST_SECONDS=0.D0
        PHASE_DIRECTION_COUNT=0
      ENDIF
C
      ALGO1='MI'
      ALGO2='  '
      ALGO3='  '
      ALGO4='  '
C
      I_DIR=0
      NSET=1
      JEL=1
      OUTDATA1='CROSS-SECTION'
      IF(I_AMP.EQ.1) THEN
        I_MI=1
        OUTDATA2='MS AMPLITUDES'
      ELSE
        I_MI=0
      ENDIF
C
      IF(SPECTRO.EQ.'PHD') THEN
        IOUT=IUO2
        OUTFILE=OUTFILE2
        STAT='UNKNOWN'
        IF(I_MI.EQ.1) THEN
          IOUT2=IUSCR2+1
          N_DOT=1
          DO J_CHAR=1,24
            IF(OUTFILE(J_CHAR:J_CHAR).EQ.'.') GOTO 888
            N_DOT=N_DOT+1
          ENDDO
  888     CONTINUE
          AMPFILE=OUTFILE(1:N_DOT)//'amp'
          OPEN(UNIT=IOUT2, FILE=AMPFILE, STATUS=STAT)
        ENDIF
      ELSEIF(SPECTRO.EQ.'APC') THEN
        IOUT=IUSCR2+1
        OUTFILE='res/phot.amp'
        STAT='UNKNOWN'
      ENDIF
C
C  Position of the light when the analyzer is along the z axis : 
C                  (X_LUM_Z,Y_LUM_Z,Z_LUM_Z)
C
      RTHLUM=THLUM*PIS180
      RPHLUM=PHLUM*PIS180
      X_LUM_Z=SIN(RTHLUM)*COS(RPHLUM)
      Y_LUM_Z=SIN(RTHLUM)*SIN(RPHLUM)
      Z_LUM_Z=COS(RTHLUM)
C
      IF(IMOD.EQ.0) THEN
C
C  The analyzer is rotated
C
        DIRLUM(1)=X_LUM_Z
        DIRLUM(2)=Y_LUM_Z
        DIRLUM(3)=Z_LUM_Z
      ELSE
C
C  The sample is rotated ---> light and analyzer rotated
C
        IF(I_EXT.EQ.0) THEN
          RTH0=THETA0*PIS180
          RPH0=PHI0*PIS180
          RTH=RTH0
          RPH=RPH0
C
C  R_L is the rotation matrix from 0z to (THETA0,PHI0) expressed as 
C    a function of the Euler angles ALPHA=PHI0, BETA=THETA0, GAMMA=-PHI0
C    It is stored as (1 2 3)
C                    (4 5 6)
C                    (7 8 9)
C
          R_L(1)=COS(RTH0)*COS(RPH0)*COS(RPH0)+SIN(RPH0)*SIN(RPH0)
          R_L(2)=COS(RTH0)*SIN(RPH0)*COS(RPH0)-SIN(RPH0)*COS(RPH0)
          R_L(3)=SIN(RTH0)*COS(RPH0)
          R_L(4)=COS(RTH0)*SIN(RPH0)*COS(RPH0)-SIN(RPH0)*COS(RPH0)
          R_L(5)=COS(RTH0)*SIN(RPH0)*SIN(RPH0)+COS(RPH0)*COS(RPH0)
          R_L(6)=SIN(RTH0)*SIN(RPH0)
          R_L(7)=-SIN(RTH0)*COS(RPH0)
          R_L(8)=-SIN(RTH0)*SIN(RPH0)
          R_L(9)=COS(RTH0)
C
C  Position of the light when the analyzer is along (THETA0,PHI0) : LUM(3)
C
          LUM(1)=X_LUM_Z*R_L(1)+Y_LUM_Z*R_L(2)+Z_LUM_Z*R_L(3)
          LUM(2)=X_LUM_Z*R_L(4)+Y_LUM_Z*R_L(5)+Z_LUM_Z*R_L(6)
          LUM(3)=X_LUM_Z*R_L(7)+Y_LUM_Z*R_L(8)+Z_LUM_Z*R_L(9)
C
        ENDIF
      ENDIF
C
      IC=(0.,1.)
      ONEC=(1.,0.)
      ZEROC=(0.,0.)
      NSCAT=NATCLU-1
      ATTSE=1.
      ATTSJ=1.
      ZSURF=VAL(1)
C
      IF((ISOM.EQ.0).OR.(JFICH.EQ.1)) THEN
        OPEN(UNIT=IOUT, FILE=OUTFILE, STATUS=STAT)
      ENDIF
C
C  Writing the headers in the output file
C
      CALL HEADERS(IOUT)
C
      IF((ISOM.EQ.0).OR.((ISOM.GT.0).AND.(JFICH.EQ.1))) THEN
        WRITE(IOUT,12) SPECTRO,OUTDATA1
        WRITE(IOUT,9) ISPIN,IDICHR,I_SO,ISFLIP,ICHKDIR,IPHI,ITHETA,IE,
     1                IPH_1,I_EXT
        IF(I_MI.EQ.1) THEN
          WRITE(IOUT2,12) SPECTRO,OUTDATA2
          WRITE(IOUT2,12) STEREO
          WRITE(IOUT2,19) ISPIN,IDICHR,I_SO,ISFLIP,ICHKDIR,IPHI,
     1                    ITHETA,IE,IPH_1,I_EXT
          WRITE(IOUT2,20) PHI0,THETA0,PHI1,THETA1,NONVOL(1)
        ENDIF
      ENDIF
C
      IF(ISOM.EQ.0) THEN
        WRITE(IOUT,79) NPLAN,NEMET,NTHETA,NPHI,NE
        IF(I_MI.EQ.1) THEN
          WRITE(IOUT2,79) NPLAN,NEMET,NTHETA,NPHI,NE
        ENDIF
      ELSEIF((ISOM.NE.0).AND.(JFICH.EQ.1)) THEN
        WRITE(IOUT,11) NTHETA,NPHI,NE
        IF(I_MI.EQ.1) THEN
          WRITE(IOUT2,11) NTHETA,NPHI,NE
        ENDIF
      ENDIF
      IJK=0
C
C   Loop over the planes
C     
      DO JPLAN=1,NPLAN
       Z=VAL(JPLAN)
       IF((IPHA.EQ.1).OR.(IPHA.EQ.2)) THEN
         DZZEM=ABS(Z-ZEM)
         IF(DZZEM.LT.SMALL) GOTO 10
         GOTO 1
       ENDIF
 10    CONTINUE
C
C   Loop over the different absorbers in a given plane
C
       DO JEMET=1,NEMET
        CALL EMETT(JEMET,IEMET,Z,SYM_AT,NATYP,EMET,NTYPEM,
     1             JNEM,*4)
        GO TO 2                                                          
   4    IF((ISORT1.EQ.0).AND.(IPRINT.GT.0)) THEN          
          IF(I_TEST.NE.2) WRITE(IUO1,51) JPLAN,NTYPEM                                        
        ENDIF                                                             
        GO TO 3  
   2    IF((ABS(EMET(3)).GT.COUPUR).AND.(IBAS.EQ.1)) GOTO 5                 
        IF((ISORT1.EQ.0).AND.(IPRINT.GT.0)) THEN          
          IF(I_TEST.NE.2) THEN 
            WRITE(IUO1,52) JPLAN,EMET(1),EMET(2),EMET(3),NTYPEM
          ENDIF                 
        ENDIF
        IF(ISOM.EQ.1) NP=JPLAN 
        ZSURFE=VAL(1)-EMET(3)    
        JATLEM=JNEM                     
C       Atom-relative geometry is direction independent. Cache it once
C       per emitter to avoid repeating subtractions and square roots for
C       every detector direction and scan point.
        IF(GEOMETRY_CACHE_ACTIVE) THEN
          DO JTYP=2,N_PROT
            DO JNUM=1,NATYP(JTYP)
              JATL=NCORR(JNUM,JTYP)
              GEOM_X(JATL)=SYM_AT(1,JATL)-EMET(1)
              GEOM_Y(JATL)=SYM_AT(2,JATL)-EMET(2)
              GEOM_Z(JATL)=SYM_AT(3,JATL)-EMET(3)
              GEOM_R(JATL)=SQRT(GEOM_X(JATL)*GEOM_X(JATL)+
     1             GEOM_Y(JATL)*GEOM_Y(JATL)+
     2             GEOM_Z(JATL)*GEOM_Z(JATL))
              GEOM_SURF(JATL)=VAL(1)-SYM_AT(3,JATL)
            ENDDO
          ENDDO
        ENDIF
C
C   Loop over the energies
C     
        DO JE=1,NE
         FMIN(0)=1.
         FMAX(0)=1.
         IF(NE.GT.1) THEN
           ECIN=E0+FLOAT(JE-1)*(EFIN-E0)/FLOAT(NE-1)
           E_PH(JE)=ELUM+FLOAT(JE-1)*(EFIN-E0)/FLOAT(NE-1)
         ELSEIF(NE.EQ.1) THEN
           ECIN=E0
           E_PH(JE)=ELUM
         ENDIF 
         IF(I_TEST.NE.1) THEN                      
           CFM=8.*PI*E_PH(JE)*FINSTRUC
         ELSE
           CFM=1.
         ENDIF
         CALL LPM(ECIN,XLPM,*6)                                           
         XLPM1=XLPM/A                                                      
         IF(IPRINT.GT.0) WRITE(IUO1,56) A,XLPM1
         IF((IPRINT.GT.0).AND.(IBAS.EQ.1)) THEN
           IF(I_TEST.NE.2) WRITE(IUO1,57) COUPUR
         ENDIF 
         IF(ITL.EQ.0) THEN
           VK(JE)=SQRT(ECIN+VINT)*CONV*A*(1.,0.)
           VK2(JE)=CABS(VK(JE)*VK(JE))
         ENDIF
         GAMMA=1./(2.*XLPM1)                                               
         IF(IPOTC.EQ.0) THEN
           VK(JE)=VK(JE)+IC*GAMMA
         ENDIF
         IF(I_TEST.NE.1) THEN                      
           VKR=REAL(VK(JE))
         ELSE
           VKR=1.
         ENDIF
         IF(I_MI.EQ.1) THEN
           WRITE(IOUT2,21) ECIN,VKR*CFM
         ENDIF
         IF((IDWSPH.EQ.1).AND.(ISPEED.EQ.1)) THEN
           IF(IDCM.GE.1) WRITE(IUO1,22)
           DO JAT=1,N_PROT
             IF(IDCM.EQ.0) THEN
               XK2UJ2=VK2(JE)*UJ2(JAT)
             ELSE
               XK2UJ2=VK2(JE)*UJ_SQ(JAT)
               WRITE(IUO1,23) JAT,UJ_SQ(JAT)*A*A
             ENDIF
             CALL DWSPH(JAT,JE,XK2UJ2,TLT,ISPEED)
             DO LAT=0,LMAX(JAT,JE)
               TL(LAT,1,JAT,JE)=TLT(LAT,1,JAT,JE)
             ENDDO
           ENDDO
         ENDIF
         IF(ABS(I_EXT).GE.1) THEN
           OPEN(UNIT=IUI6, FILE=INFILE6, STATUS='OLD')
           READ(IUI6,13) I_DIR,NSET,N_DUM1
           READ(IUI6,14) I_DUM1,N_DUM2,N_DUM3
         ENDIF
C
C   Initialization of TAU(INDJ,LINFMAX,JTYP)
C
         JATL=0
         DO JTYP=1,N_PROT
           NBTYP=NATYP(JTYP)
           LMJ=LMAX(JTYP,JE)
           DO JNUM=1,NBTYP
             JATL=JATL+1
             DO LF=LF1,LF2,ISTEP_LF
               ILF=LF*LF+LF+1
               DO MF=-LF,LF
                 INDF=ILF+MF
                 DO LJ=0,LMJ
                   ILJ=LJ*LJ+LJ+1
                   DO MJ=-LJ,LJ 
                     INDJ=ILJ+MJ
                     TAU(INDJ,INDF,JATL)=ZEROC
                   ENDDO
                 ENDDO
               ENDDO
             ENDDO
           ENDDO
         ENDDO
C
C   Storage of the coupling matrix elements MLFLI along the basis 
C                       directions X,Y ET Z
C
C   These basis directions refer to the polarization if IDICHR = 0
C                 but to the light when IDICHR = 1
C
C                      JBASE = 1 : X
C                      JBASE = 2 : Y
C                      JBASE = 3 : Z
C
         DO MI=-LI,LI
           DO LF=LF1,LF2,ISTEP_LF
             LR=1+(1+LF-LI)/2
             DELTA=DLT(JE,NTYPEM,NNL,LR)
             RD=RHOK(JE,NTYPEM,NNL,LR,1)
             DO MF=-LF,LF
               IF((MF.LT.MI-1).OR.(MF.GT.MI+1)) GOTO 333
               IF((INITL.EQ.0).AND.(MF.NE.MI)) GOTO 333
               MR=2+MF-MI
               CALL COUMAT(ITL,MI,LF,MF,DELTA,RD,MATRIX)
               DO JBASE=1,3
                 MLFLI(1,MI,MR,LR,JBASE)=MATRIX(JBASE,1)
                 IF(IDICHR.GE.1) THEN
                   MLFLI(2,MI,MR,LR,JBASE)=MATRIX(JBASE,2)
                 ENDIF
               ENDDO
 333           CONTINUE
             ENDDO
           ENDDO
         ENDDO
C
C   Matrix inversion for the calculation of TAU
C
        IF(I_TEST.EQ.2) GOTO 666
        CALL INV_MAT_MS(JE,TAU)
        GPU_SCATTER_ACTIVE=.FALSE.
        IF((GPU_SCATTER_SETTING.EQ.'1').AND.(I_TEST.NE.2).AND.
     1     (SPECTRO.EQ.'PHD')) THEN
          SCATTER_ATOM_TYPE=0
          SCATTER_ATOM_LMAX=-1
          N_SCATTER_ATOMS=0
          DO JTYP=2,N_PROT
            DO JNUM=1,NATYP(JTYP)
              JATL=NCORR(JNUM,JTYP)
              N_SCATTER_ATOMS=N_SCATTER_ATOMS+1
              SCATTER_ATOM_TYPE(JATL)=JTYP-1
              SCATTER_ATOM_LMAX(JATL)=LMAX(JTYP,JE)
              SCATTER_ATOM_ORDER(N_SCATTER_ATOMS)=JATL
            ENDDO
          ENDDO
          GPU_SCATTER_STATUS=PED_GPU_SCATTER_UPLOAD_TAU(TAU,
     1      NATCLU_M,LINMAX,LINFMAX,NL_M,NATM,LI_M,
     2      N_SCATTER_ATOMS)
          GPU_SCATTER_ACTIVE=GPU_SCATTER_STATUS.EQ.1
        ENDIF
 666    CONTINUE
C
C    Calculation of the Photoelectron Diffraction formula
C
C 
C    Loop over the 'fixed' angle
C
  15     DO J_FIXED=1,N_FIXED
          IF(N_FIXED.GT.1) THEN
            IF(I_EXT.EQ.0) THEN
              FIX_STEP=(FIX1-FIX0)/FLOAT(N_FIXED-1)
              XINCRF=FLOAT(J_FIXED-1)*FIX_STEP
            ELSE
              XINCRF=0.
            ENDIF
          ELSEIF(N_FIXED.EQ.1) THEN
            XINCRF=0.
          ENDIF
          IF(ABS(I_EXT).GE.1) THEN
            READ(IUI6,86) JSET,JLINE,THD,PHD
            IF(I_EXT.EQ.-1) BACKSPACE IUI6
            THETA0=THD
            PHI0=PHD
          ENDIF
          IF(IPH_1.EQ.1) THEN
             IF(I_EXT.EQ.0) THEN
               DPHI=PHI0+XINCRF
             ELSE
               DPHI=PHD
             ENDIF
             RPHI=DPHI*PIS180
             IF(IPRINT.GT.0) WRITE(IUO1,66) DPHI
          ELSE
             ISAUT=0
             IF(I_EXT.EQ.0) THEN
               DTHETA=THETA0+XINCRF
             ELSE
               DTHETA=THD
             ENDIF
             RTHETA=DTHETA*PIS180
             IF(ABS(DTHETA).GT.90.) ISAUT=ISAUT+1
             IF(I_EXT.GE.1) ISAUT=0
             IF(I_TEST.EQ.2)  ISAUT=0
             IF(ISAUT.GT.0) GOTO 8
             IF(IPRINT.GT.0) WRITE(IUO1,65) DTHETA
             IF((IPRINT.GT.0).AND.(I_TEST.NE.2)) WRITE(IUO1,59)
             IF((IPRINT.EQ.1).AND.(I_TEST.NE.2)) WRITE(IUO1,60)
C
C  THETA-dependent number of PHI points for stereographic 
C     representation (to obtain a uniform sampling density).
C     (Courtesy of J. Osterwalder - University of Zurich)
C
             IF(STEREO.EQ.'YES') THEN
               N_SCAN=INT((SCAN1-SCAN0)*SIN(RTHETA)/FIX_STEP+SMALL)+1
             ENDIF
C
          ENDIF
          IF((N_FIXED.GT.1).AND.(IMOD.EQ.1)) THEN
C
C  When there are several sets of scans (N_FIXED > 1), 
C   the initial position LUM of the light is recalculated
C      for each initial position (RTH,RPH) of the analyzer
C
            IF(IPH_1.EQ.1) THEN
                RTH=THETA0*PIS180
                RPH=RPHI
            ELSE
              RTH=RTHETA
              RPH=PHI0*PIS180
            ENDIF
C
            R_L(1)=COS(RTH)*COS(RPH)
            R_L(2)=-SIN(RPH)
            R_L(3)=SIN(RTH)*COS(RPH)
            R_L(4)=COS(RTH)*SIN(RPH)
            R_L(5)=COS(RPH)
            R_L(6)=SIN(RTH)*SIN(RPH)
            R_L(7)=-SIN(RTH)
            R_L(8)=0.
            R_L(9)=COS(RTH)
C
            LUM(1)=X_LUM_Z*R_L(1)+Y_LUM_Z*R_L(2)+Z_LUM_Z*R_L(3)
            LUM(2)=X_LUM_Z*R_L(4)+Y_LUM_Z*R_L(5)+Z_LUM_Z*R_L(6)
            LUM(3)=X_LUM_Z*R_L(7)+Y_LUM_Z*R_L(8)+Z_LUM_Z*R_L(9)
          ENDIF
C
C    Loop over the scanned angle
C
          DO J_SCAN=1,N_SCAN
           IF(N_SCAN.GT.1) THEN
             XINCRS=FLOAT(J_SCAN-1)*(SCAN1-SCAN0)/FLOAT(N_SCAN-1)
           ELSEIF(N_SCAN.EQ.1) THEN
             XINCRS=0.
           ENDIF
           IF(I_EXT.EQ.-1) THEN
             READ(IUI6,86) JSET,JLINE,THD,PHD
             BACKSPACE IUI6
           ENDIF
           IF(IPH_1.EQ.1) THEN
             ISAUT=0
             IF(I_EXT.EQ.0) THEN
               DTHETA=THETA0+XINCRS
             ELSE
               DTHETA=THD
             ENDIF
             RTHETA=DTHETA*PIS180
             IF(ABS(DTHETA).GT.90.) ISAUT=ISAUT+1
             IF(I_EXT.GE.1) ISAUT=0
             IF(I_TEST.EQ.2)  ISAUT=0
             IF(ISAUT.GT.0) GOTO 8
             IF(IPRINT.GT.0) WRITE(IUO1,65) DTHETA
             IF((IPRINT.GT.0).AND.(I_TEST.NE.2)) WRITE(IUO1,59)
             IF((IPRINT.EQ.1).AND.(I_TEST.NE.2)) WRITE(IUO1,60)
           ELSE
             IF(I_EXT.EQ.0) THEN
               DPHI=PHI0+XINCRS
             ELSE
               DPHI=PHD
             ENDIF
             RPHI=DPHI*PIS180
             IF(IPRINT.GT.0) WRITE(IUO1,66) DPHI
           ENDIF 
C
C  Loop over the sets of directions to average over (for gaussian average)
C
C
           SSETDIR_1=0.
           SSETDIF_1=0.
           SSETDIR_2=0.
           SSETDIF_2=0.
C
           SSET2DIR_1=0.
           SSET2DIF_1=0.
           SSET2DIR_2=0.
           SSET2DIF_2=0.
C
           IF(I_EXT.EQ.-1) THEN
             JREF=INT(NSET)/2+1
           ELSE
             JREF=1
           ENDIF
C
           DO J_SET=1,NSET
           IF(I_EXT.EQ.-1) THEN
             READ(IUI6,86) JSET,JLINE,THD,PHD,W
             DTHETA=THD
             DPHI=PHD
             RTHETA=DTHETA*PIS180
             RPHI=DPHI*PIS180
C
C  Here, there are several sets of scans (NSET > 1), so
C   the initial position LUM of the light must be 
C   recalculated for each initial position of the analyzer
C
             RTH=TH_0(J_SET)*PIS180
             RPH=PH_0(J_SET)*PIS180
C
             IF(IMOD.EQ.1) THEN
               R_L(1)=COS(RTH)*COS(RPH)
               R_L(2)=-SIN(RPH)
               R_L(3)=SIN(RTH)*COS(RPH)
               R_L(4)=COS(RTH)*SIN(RPH)
               R_L(5)=COS(RPH)
               R_L(6)=SIN(RTH)*SIN(RPH)
               R_L(7)=-SIN(RTH)
               R_L(8)=0.
               R_L(9)=COS(RTH)
C
               LUM(1)=X_LUM_Z*R_L(1)+Y_LUM_Z*R_L(2)+Z_LUM_Z*R_L(3)
               LUM(2)=X_LUM_Z*R_L(4)+Y_LUM_Z*R_L(5)+Z_LUM_Z*R_L(6)
               LUM(3)=X_LUM_Z*R_L(7)+Y_LUM_Z*R_L(8)+Z_LUM_Z*R_L(9)
C           
             ENDIF
           ELSE
             W=1.
           ENDIF
C
           IF(I_EXT.EQ.-1) PRINT 89
C
           CALL DIRAN(VINT,ECIN,JEL)
C
           IF(J_SET.EQ.JREF) THEN
             DTHETAP=DTHETA
             DPHIP=DPHI
           ENDIF
C
           IF(I_EXT.EQ.-1) THEN
             WRITE(IUO1,88) DTHETA,DPHI
           ENDIF
C
C     ..........          Case IMOD=1 only          ..........
C
C  Calculation of the position of the light when the analyzer is at 
C   (THETA,PHI). DIRLUM is the direction of the light and its initial 
C   value (at (THETA0,PHI0)) is LUM. AXE is the direction of the theta 
C   rotation axis and EPS is defined so that (AXE,DIRLUM,EPS) is a 
C   direct orthonormal basis. The transform of a vector R by a rotation
C   of OMEGA about AXE is then given by
C
C     R' = R COS(OMEGA) + (AXE.R)(1-COS(OMEGA)) AXE + (AXE^R) SIN(OMEGA)
C
C   Here, DIRANA is the internal direction of the analyzer and ANADIR
C                      its external position
C
C   Note that when the initial position of the analyzer is (RTH,RPH) 
C    which coincides with (RTH0,RPH0) only for the first fixed angle
C
           IF(IMOD.EQ.1) THEN
             IF(ITHETA.EQ.1) THEN
               AXE(1)=-SIN(RPH)
               AXE(2)=COS(RPH)
               AXE(3)=0.
               RANGLE=RTHETA-RTH
             ELSEIF(IPHI.EQ.1) THEN
               AXE(1)=0.
               AXE(2)=0.
               AXE(3)=1.
               RANGLE=RPHI-RPH
             ENDIF
             CALL PRVECT(AXE,LUM,EPS,CVECT)
             PRS=PRSCAL(AXE,LUM)
             IF(J_SCAN.EQ.1) THEN
               DIRLUM(1)=LUM(1)
               DIRLUM(2)=LUM(2)
               DIRLUM(3)=LUM(3)
             ELSE
               DIRLUM(1)=LUM(1)*COS(RANGLE)+PRS*(1.-COS(RANGLE))
     1                   *AXE(1)+SIN(RANGLE)*EPS(1)
               DIRLUM(2)=LUM(2)*COS(RANGLE)+PRS*(1.-COS(RANGLE))
     1                   *AXE(2)+SIN(RANGLE)*EPS(2)
               DIRLUM(3)=LUM(3)*COS(RANGLE)+PRS*(1.-COS(RANGLE))
     1                   *AXE(3)+SIN(RANGLE)*EPS(3)
             ENDIF
           ENDIF
           IF(DIRLUM(3).GT.1.) DIRLUM(3)=1.
           IF(DIRLUM(3).LT.-1.) DIRLUM(3)=-1.
           THETALUM=ACOS(DIRLUM(3))
           IF(I_TEST.EQ.2) THETALUM=-THETALUM
           COEF=DIRLUM(1)+IC*DIRLUM(2)
           CALL ARCSIN(COEF,DIRLUM(3),PHILUM)
           ANALUM=ANADIR(1,1)*DIRLUM(1) + 
     1            ANADIR(2,1)*DIRLUM(2) +
     2            ANADIR(3,1)*DIRLUM(3)
C
           SEPSDIR_1=0.
           SEPSDIF_1=0.
           SEPSDIR_2=0.
           SEPSDIF_2=0.
C
C    Loop over the directions of polarization
C
           DO JEPS=1,NEPS
            IF((JEPS.EQ.1).AND.(IPOL.GE.0)) THEN
              DIRPOL(1,JEPS)=COS(THETALUM)*COS(PHILUM)
              DIRPOL(2,JEPS)=COS(THETALUM)*SIN(PHILUM)
              DIRPOL(3,JEPS)=-SIN(THETALUM)
            ELSE
              DIRPOL(1,JEPS)=-SIN(PHILUM)
              DIRPOL(2,JEPS)=COS(PHILUM)
              DIRPOL(3,JEPS)=0.
            ENDIF
            IF(ABS(IPOL).EQ.1) THEN                                                
              IF(IPRINT.GT.0) THEN
                WRITE(IUO1,61) (DIRANA(J,1),J=1,3),
     1                         (DIRLUM(K),K=1,3),       
     2                         (DIRPOL(K,1),K=1,3),
     3                          ANALUM
              ENDIF                                                           
            ELSE                                                              
              IF((JEPS.EQ.1).AND.(IPRINT.GT.0)) THEN                          
                WRITE(IUO1,63) (DIRANA(J,1),J=1,3),
     1                         (DIRLUM(K),K=1,3),ANALUM  
              ENDIF                                                           
            ENDIF
            IF((JEPS.EQ.1).AND.(I_EXT.EQ.-1)) PRINT 89
C
C   Calculation of the coupling matrix MLIL0 
C
            DO MI=-LI,LI
              DO LF=LF1,LF2,ISTEP_LF
                LR=1+(1+LF-LI)/2
                LRR=3*(LR-1)
                DO MF=-LF,LF
                  MR=2+MF-MI
                  IF((MF.LT.MI-1).OR.(MF.GT.MI+1)) GOTO 777
                  IF((INITL.EQ.0).AND.(MF.NE.MI)) GOTO 777
                  LMR=LRR+MR
                  IF(IDICHR.EQ.0) THEN 
                    IF(I_TEST.NE.1) THEN                   
                      MLIL0(1,MI,LMR)=MLFLI(1,MI,MR,LR,1)*
     1                                   DIRPOL(1,JEPS) +
     2                                   MLFLI(1,MI,MR,LR,2)*
     3                                   DIRPOL(2,JEPS) +
     4                                   MLFLI(1,MI,MR,LR,3)*
     5                                   DIRPOL(3,JEPS)
                    ELSE
                      MLIL0(1,MI,LMR)=ONEC
                    ENDIF
                  ELSEIF(IDICHR.GE.1) THEN
                    IF(I_TEST.NE.1) THEN                   
                      MLIL0(1,MI,LMR)=MLFLI(1,MI,MR,LR,1)*
     1                                   DIRLUM(1) +
     2                                   MLFLI(1,MI,MR,LR,2)*
     3                                   DIRLUM(2) +
     4                                   MLFLI(1,MI,MR,LR,3)*
     5                                   DIRLUM(3)
                      MLIL0(2,MI,LMR)=MLFLI(2,MI,MR,LR,1)*
     1                                   DIRLUM(1) +
     2                                   MLFLI(2,MI,MR,LR,2)*
     3                                   DIRLUM(2) +
     4                                   MLFLI(2,MI,MR,LR,3)*
     5                                   DIRLUM(3)
                    ELSE
                      MLIL0(1,MI,LMR)=ONEC
                    ENDIF
                  ENDIF
  777             CONTINUE
                ENDDO
              ENDDO
            ENDDO
C           Atom lists are fixed for this PHDDIF call; MLIL0 is fixed
C           across directions for this polarization. Upload them once;
C           only YLM and attenuation vary with JDIR.
            IF(GPU_SCATTER_ACTIVE) THEN
              GPU_SCATTER_STATUS=PED_GPU_SCATTER_CONFIGURE_STATIC(
     1          SCATTER_ATOM_TYPE,SCATTER_ATOM_LMAX,
     2          SCATTER_ATOM_ORDER,MLIL0,1)
              IF(GPU_SCATTER_STATUS.NE.1) THEN
                GPU_SCATTER_ACTIVE=.FALSE.
                CALL PED_GPU_SCATTER_END()
              ENDIF
            ENDIF
C
            SRDIF_1=0.
            SRDIR_1=0.
            SRDIF_2=0.
            SRDIR_2=0.

C
C    Loop over the different directions of the analyzer contained in a cone
C
C     Directions are independent for PED output. Amplitude records are
C     buffered per direction and flushed below in their original order.
C     Keep mutable Debye-Waller state and phase counters serial.
            PARALLEL_MI=OMP_MI_SETTING.EQ.'1'.AND.
     1          (.NOT.PHASE_TIMING).AND.
     2          (.NOT.GPU_SCATTER_ACTIVE).AND.
     2          (OMP_GET_MAX_THREADS().GT.1).AND.
     3          (SPECTRO.EQ.'PHD').AND.(NDIR.EQ.1).AND.
     4          (LI.GT.0).AND.(I_EXT.EQ.0).AND.
     5          (IDCM.LT.1).AND.
     6          (.NOT.((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)))
            IF(PARALLEL_MI) THEN
              PARALLEL_ALLOC_STATUS=0
              IF(I_MI.EQ.1) THEN
                ALLOCATE(AMP_RECORD_1(-LI:LI,NDIR),
     1                   AMP_RECORD_2(-LI:LI,NDIR),
     2                   STAT=PARALLEL_ALLOC_STATUS)
              ENDIF
              IF(PARALLEL_ALLOC_STATUS.NE.0) THEN
                IF(ALLOCATED(AMP_RECORD_1))
     1            DEALLOCATE(AMP_RECORD_1)
                IF(ALLOCATED(AMP_RECORD_2))
     1            DEALLOCATE(AMP_RECORD_2)
                PARALLEL_MI=.FALSE.
              ELSEIF((OMP_DIAGNOSTIC_SETTING.EQ.'1').AND.
     1               (.NOT.OMP_DIAGNOSTIC_PRINTED)) THEN
                WRITE(*,*) 'MSSPEC_OMP mode=mi threads=',
     1            OMP_GET_MAX_THREADS(),' count=',2*LI+1
                OMP_DIAGNOSTIC_PRINTED=.TRUE.
              ENDIF
            ENDIF
            PARALLEL_DIRECTIONS=.NOT.PHASE_TIMING.AND.
     1          (OMP_GET_MAX_THREADS().GT.1).AND.
     2          (SPECTRO.EQ.'PHD').AND.
     3          (NDIR.GT.1).AND.
     4          (.NOT.GPU_SCATTER_ACTIVE).AND.
     5          (IDCM.LT.1).AND.
     6          (.NOT.((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)))
            IF(PARALLEL_DIRECTIONS) THEN
              IF((OMP_DIAGNOSTIC_SETTING.EQ.'1').AND.
     1           (.NOT.OMP_DIAGNOSTIC_PRINTED)) THEN
                WRITE(*,*) 'MSSPEC_OMP directions=enabled threads=',
     1            OMP_GET_MAX_THREADS(),' I_MI=',I_MI,' IDCM=',IDCM,
     2            ' ISPEED=',ISPEED,' IDWSPH=',IDWSPH
                OMP_DIAGNOSTIC_PRINTED=.TRUE.
              ENDIF
              ALLOCATE(DIR_SRDIR_1(NDIR),DIR_SRDIF_1(NDIR),
     1                 DIR_SRDIR_2(NDIR),DIR_SRDIF_2(NDIR),
     2                 STAT=PARALLEL_ALLOC_STATUS)
              IF((PARALLEL_ALLOC_STATUS.EQ.0).AND.(I_MI.EQ.1)) THEN
                ALLOCATE(AMP_RECORD_1(-LI:LI,NDIR),
     1                   AMP_RECORD_2(-LI:LI,NDIR),
     2                   STAT=PARALLEL_ALLOC_STATUS)
              ENDIF
              IF(PARALLEL_ALLOC_STATUS.NE.0) THEN
                IF(ALLOCATED(DIR_SRDIR_1)) DEALLOCATE(DIR_SRDIR_1)
                IF(ALLOCATED(DIR_SRDIF_1)) DEALLOCATE(DIR_SRDIF_1)
                IF(ALLOCATED(DIR_SRDIR_2)) DEALLOCATE(DIR_SRDIR_2)
                IF(ALLOCATED(DIR_SRDIF_2)) DEALLOCATE(DIR_SRDIF_2)
                IF(ALLOCATED(AMP_RECORD_1))
     1            DEALLOCATE(AMP_RECORD_1)
                IF(ALLOCATED(AMP_RECORD_2))
     1            DEALLOCATE(AMP_RECORD_2)
                PARALLEL_DIRECTIONS=.FALSE.
              ELSEIF(I_MI.EQ.1) THEN
                AMP_RECORD_1=' '
                AMP_RECORD_2=' '
              ENDIF
            ENDIF
            IF((OMP_DIAGNOSTIC_SETTING.EQ.'1').AND.
     1         (.NOT.OMP_DIAGNOSTIC_PRINTED)) THEN
              WRITE(*,*) 'MSSPEC_OMP directions=disabled threads=',
     1          OMP_GET_MAX_THREADS(),' I_MI=',I_MI,' IDCM=',IDCM,
     2          ' ISPEED=',ISPEED,' IDWSPH=',IDWSPH,
     3          ' PHASE_TIMING=',PHASE_TIMING,' SPECTRO=',SPECTRO,
     4          ' NDIR=',NDIR,' N_SCAN=',N_SCAN,' LI=',LI,
     5          ' I_EXT=',I_EXT,' I_TEST=',I_TEST
              OMP_DIAGNOSTIC_PRINTED=.TRUE.
            ENDIF
            CPU_SCATTER_HOIST_ACTIVE=
     1          (CPU_SCATTER_HOIST_SETTING.EQ.'1').AND.
     2          (LI.GT.0).AND.(INITL.NE.0).AND.(I_TEST.NE.2).AND.
     3          (.NOT.GPU_SCATTER_ACTIVE).AND.(.NOT.PARALLEL_MI)
            IF((CPU_SCATTER_HOIST_SETTING.EQ.'1').AND.
     1         (OMP_DIAGNOSTIC_SETTING.EQ.'1').AND.
     2         (.NOT.CPU_SCATTER_HOIST_DIAG_PRINTED)) THEN
              WRITE(*,*) 'MSSPEC_CPU_SCATTER_HOIST active=',
     1          CPU_SCATTER_HOIST_ACTIVE,' LI=',LI,' INITL=',INITL,
     2          ' GPU=',GPU_SCATTER_ACTIVE,' parallel_mi=',PARALLEL_MI
              CPU_SCATTER_HOIST_DIAG_PRINTED=.TRUE.
            ENDIF
C$OMP PARALLEL DO DEFAULT(SHARED) IF(PARALLEL_DIRECTIONS)
C$OMP& PRIVATE(ATTSE,SMIDIR_1,SMIDIF_1,SMIDIR_2,SMIDIF_2,LME,LMJ)
C$OMP& PRIVATE(JTYP,NBTYP,JNUM,JATL,XOJ,YOJ,ZOJ,ROJ,ZSURFJ)
C$OMP& PRIVATE(ATTSJ,CSTHJR,CTROIS1,CSKZ2J,UJJ,XK2UJ2,DWTER)
C$OMP& PRIVATE(YLMR,YLMR_CACHE,YLME,MI,SJDIR_1,SJDIF_1)
C$OMP& PRIVATE(SJDIR_2,SJDIF_2,LF,LR,LRR,ILF,R2,MF,MR,LMR,INDF)
C$OMP& PRIVATE(SL0DIF,L0,IL0,IND01,IND02,SLJDIF,SLF_1,SLF_2)
C$OMP& PRIVATE(LJ,ILJ,SMJDIF,MJ,INDJ1,INDJ2,ATT_M,ATT_CACHE)
C$OMP& PRIVATE(MII,SLF_MI_CACHE,SJDIF_MI_CACHE)
            DO JDIR=1,NDIR
             IF(PHASE_TIMING)
     1          CALL SYSTEM_CLOCK(COUNT=PHASE_DIR_START)
             IF(IATTS.EQ.1) THEN
               ATTSE=EXP(-ZSURFE*GAMMA/DIRANA(3,JDIR))
             ENDIF
C
             SMIDIR_1=0.
             SMIDIF_1=0.
             SMIDIR_2=0.
             SMIDIF_2=0.
C
C    Loop over the equiprobable azimuthal quantum numbers MI corresponding 
C                          to the initial state LI
C
             LME=LMAX(1,JE)
             IF(PHASE_TIMING)
     1          CALL SYSTEM_CLOCK(COUNT=PHASE_HARMONIC_START)
             CALL HARSPH(NL_M,THETAR(JDIR),PHIR(JDIR),YLME,LME)
             IF(PHASE_TIMING) THEN
               CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
               PHASE_HARMONIC_SECONDS=PHASE_HARMONIC_SECONDS+
     1          DBLE(PHASE_NOW-PHASE_HARMONIC_START)/
     2          DBLE(PHASE_RATE)
             ENDIF
             IF(I_TEST.NE.2) THEN
               DO JTYP=2,N_PROT
                 IF(NATYP(JTYP).GT.0) THEN
                   LMJ=LMAX(JTYP,JE)
                   IF(PHASE_TIMING)
     1             CALL SYSTEM_CLOCK(COUNT=PHASE_HARMONIC_START)
                 CALL HARSPH(NL_M,THETAR(JDIR),PHIR(JDIR),YLMR,
     1                       LMJ)
                 IF(PHASE_TIMING) THEN
                   CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                   PHASE_HARMONIC_SECONDS=PHASE_HARMONIC_SECONDS+
     1               DBLE(PHASE_NOW-PHASE_HARMONIC_START)/
     2               DBLE(PHASE_RATE)
                 ENDIF
                   YLMR_CACHE(:,:,JTYP)=YLMR
                 ENDIF
               ENDDO
               IF(PHASE_TIMING)
     1           CALL SYSTEM_CLOCK(COUNT=PHASE_PRECOMP_START)
               DO JTYP=2,N_PROT
                NBTYP=NATYP(JTYP)
                DO JNUM=1,NBTYP
                 JATL=NCORR(JNUM,JTYP)
                 IF(GEOMETRY_CACHE_ACTIVE) THEN
                   XOJ=GEOM_X(JATL)
                   YOJ=GEOM_Y(JATL)
                   ZOJ=GEOM_Z(JATL)
                   ROJ=GEOM_R(JATL)
                   ZSURFJ=GEOM_SURF(JATL)
                 ELSE
                   XOJ=SYM_AT(1,JATL)-EMET(1)
                   YOJ=SYM_AT(2,JATL)-EMET(2)
                   ZOJ=SYM_AT(3,JATL)-EMET(3)
                   ROJ=SQRT(XOJ*XOJ+YOJ*YOJ+ZOJ*ZOJ)
                   ZSURFJ=VAL(1)-SYM_AT(3,JATL)
                 ENDIF
                 ATTSJ=1.
                 IF(IATTS.EQ.1) THEN
                   ATTSJ=EXP(-ZSURFJ*GAMMA/DIRANA(3,JDIR))
                 ENDIF
                 CSTHJR=(XOJ*DIRANA(1,JDIR)+YOJ*DIRANA(2,JDIR)+
     1                   ZOJ*DIRANA(3,JDIR))/ROJ
                 IF(.NOT.((IDWSPH.EQ.1).AND.(ISPEED.EQ.1))) THEN
                   CTROIS1=ZOJ/ROJ
                   IF(CTROIS1.GT.1.) THEN
                     CTROIS1=1.
                   ELSEIF(CTROIS1.LT.-1.) THEN
                     CTROIS1=-1.
                   ENDIF
                   IF(IDCM.GE.1) THEN
                     UJ2(JTYP)=UJ_SQ(JTYP)
                   ENDIF
                   IF(ABS(ZSURFJ).LE.SMALL) THEN
                     IF(ABS(CSTHJR-1.).GT.SMALL) THEN
                       CSKZ2J=(DIRANA(3,JDIR)-CTROIS1)*
     1                       (DIRANA(3,JDIR)-CTROIS1)/
     2                       (2.-2.*CSTHJR)
                     ELSE
                       CSKZ2J=1.
                     ENDIF
                     UJJ=UJ2(JTYP)*(1.+CSKZ2J*(RSJ-1.))
                   ELSE
                     UJJ=UJ2(JTYP)
                   ENDIF
                   IF((ISPEED.EQ.0).AND.(IDWSPH.EQ.1)) THEN
                     XK2UJ2=VK2(JE)*UJJ
                     CALL DWSPH(JTYP,JE,XK2UJ2,TLT,ISPEED)
                   ENDIF
                 ENDIF
                 IF(IDWSPH.EQ.1) THEN
                   DWTER=1.
                 ELSE
                   DWTER=EXP(-VK2(JE)*UJJ*(1.-CSTHJR))
                 ENDIF
                 IF(JATL.EQ.JATLEM) THEN
                   ATT_CACHE(JATL)=ATTSE*DWTER
                 ELSE
                   ATT_CACHE(JATL)=ATTSJ*DWTER*
     1                CEXP(-IC*VK(JE)*ROJ*CSTHJR)
                 ENDIF
                ENDDO
               ENDDO
               IF(PHASE_TIMING) THEN
                 CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                 PHASE_PRECOMP_SECONDS=PHASE_PRECOMP_SECONDS+
     1            DBLE(PHASE_NOW-PHASE_PRECOMP_START)/
     2            DBLE(PHASE_RATE)
               ENDIF
             ENDIF
             IF(GPU_SCATTER_ACTIVE) THEN
               IF(PHASE_TIMING)
     1           CALL SYSTEM_CLOCK(COUNT=PHASE_SCATTER_START)
               GPU_SCATTER_STATUS=PED_GPU_SCATTER_DIRECTION(
     1           YLMR_CACHE,ATT_CACHE,SCATTER_ATOM_TYPE,
     2           SCATTER_ATOM_LMAX,SCATTER_ATOM_ORDER,MLIL0,
     3           GPU_SCATTER_OUTPUT,LI,LF1,LF2,ISTEP_LF,INITL,IDICHR)
               IF(PHASE_TIMING) THEN
                 CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                 PHASE_GPU_SCATTER_SECONDS=
     1             PHASE_GPU_SCATTER_SECONDS+
     2             DBLE(PHASE_NOW-PHASE_SCATTER_START)/
     3             DBLE(PHASE_RATE)
               ENDIF
               IF(GPU_SCATTER_STATUS.NE.1) THEN
                 GPU_SCATTER_ACTIVE=.FALSE.
                 CALL PED_GPU_SCATTER_END()
               ENDIF
             ENDIF
             IF(CPU_SCATTER_HOIST_ACTIVE) THEN
               IF(PHASE_TIMING)
     1           CALL SYSTEM_CLOCK(COUNT=PHASE_CPU_HOIST_START)
               SJDIF_MI_CACHE=ZEROC
               DO JTYP=2,N_PROT
                NBTYP=NATYP(JTYP)
                LMJ=LMAX(JTYP,JE)
                DO JNUM=1,NBTYP
                 JATL=NCORR(JNUM,JTYP)
                 ATT_M=ATT_CACHE(JATL)
                 SLF_MI_CACHE=ZEROC
                 DO LF=LF1,LF2,ISTEP_LF
                  LR=1+(1+LF-LI)/2
                  LRR=3*(LR-1)
                  ILF=LF*LF+LF+1
                  DO MF=-LF,LF
                   IF((MF.LT.-LI-1).OR.(MF.GT.LI+1)) GOTO 558
                   INDF=ILF+MF
                   SLJDIF=ZEROC
                   DO LJ=0,LMJ
                    ILJ=LJ*LJ+LJ+1
                    SMJDIF=YLMR_CACHE(LJ,0,JTYP)*
     1                       TAU(ILJ,INDF,JATL)
                    IF(LJ.GT.0) THEN
                     DO MJ=1,LJ
                      INDJ1=ILJ+MJ
                      INDJ2=ILJ-MJ
                      SMJDIF=SMJDIF+
     1                  (YLMR_CACHE(LJ,MJ,JTYP)*
     2                   TAU(INDJ1,INDF,JATL)+
     3                   YLMR_CACHE(LJ,-MJ,JTYP)*
     4                   TAU(INDJ2,INDF,JATL))
                     ENDDO
                    ENDIF
                    SLJDIF=SLJDIF+SMJDIF
                   ENDDO
                   DO MII=-LI,LI
                    IF((MF.LT.MII-1).OR.(MF.GT.MII+1)) GOTO 559
                    MR=2+MF-MII
                    LMR=LRR+MR
                    SLF_MI_CACHE(1,MII)=SLF_MI_CACHE(1,MII)+
     1                   SLJDIF*MLIL0(1,MII,LMR)
                    IF(IDICHR.GE.1) THEN
                     SLF_MI_CACHE(2,MII)=SLF_MI_CACHE(2,MII)+
     1                   SLJDIF*MLIL0(2,MII,LMR)
                    ENDIF
 559                CONTINUE
                   ENDDO
 558               CONTINUE
                  ENDDO
                 ENDDO
                 DO MII=-LI,LI
                  SJDIF_MI_CACHE(1,MII)=SJDIF_MI_CACHE(1,MII)+
     1                 SLF_MI_CACHE(1,MII)*ATT_M
                  IF(IDICHR.GE.1) THEN
                   SJDIF_MI_CACHE(2,MII)=SJDIF_MI_CACHE(2,MII)+
     1                 SLF_MI_CACHE(2,MII)*ATT_M
                  ENDIF
                 ENDDO
                ENDDO
               ENDDO
               IF(PHASE_TIMING) THEN
                 CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                 PHASE_CPU_HOIST_SECONDS=
     1             PHASE_CPU_HOIST_SECONDS+
     2             DBLE(PHASE_NOW-PHASE_CPU_HOIST_START)/
     3             DBLE(PHASE_RATE)
               ENDIF
             ENDIF
C$OMP PARALLEL DO DEFAULT(SHARED) IF(PARALLEL_MI)
C$OMP& REDUCTION(+:SMIDIR_1,SMIDIF_1,SMIDIR_2,SMIDIF_2)
C$OMP& PRIVATE(LMJ)
C$OMP& PRIVATE(JTYP,NBTYP,JNUM,JATL,XOJ,YOJ,ZOJ,ROJ)
C$OMP& PRIVATE(ZSURFJ,ATTSJ,CSTHJR,CTROIS1,CSKZ2J,UJJ)
C$OMP& PRIVATE(XK2UJ2,DWTER,SJDIR_1,SJDIF_1,SJDIR_2,SJDIF_2)
C$OMP& PRIVATE(LF,LR,LRR,ILF,R2,MF,MR,LMR,INDF)
C$OMP& PRIVATE(SL0DIF,L0,M0,IL0,IND01,IND02,SLJDIF,SLF_1,SLF_2)
C$OMP& PRIVATE(LJ,ILJ,SMJDIF,MJ,INDJ1,INDJ2,ATT_M)
             DO MI=-LI,LI
              SJDIR_1=ZEROC
              SJDIF_1=ZEROC
              SJDIR_2=ZEROC
              SJDIF_2=ZEROC
C
C    Calculation of the direct emission (used a a reference for the output)
C
              IF(PHASE_TIMING)
     1          CALL SYSTEM_CLOCK(COUNT=PHASE_TICK)
              DO LF=LF1,LF2,ISTEP_LF
                LR=1+(1+LF-LI)/2
                LRR=3*(LR-1)
                ILF=LF*LF+LF+1
                IF(ISPEED.EQ.1) THEN
                  R2=TL(LF,1,1,JE)
                ELSE
                  R2=TLT(LF,1,1,JE)
                ENDIF
                DO MF=-LF,LF
                  MR=2+MF-MI
                  LMR=LRR+MR
                  INDF=ILF+MF
                  IF((MF.LT.MI-1).OR.(MF.GT.MI+1)) GOTO 444
                  IF((INITL.EQ.0).AND.(MF.NE.MI)) GOTO 444
                  SJDIR_1=SJDIR_1+YLME(LF,MF)*ATTSE*MLIL0(1,MI,LMR)*
     1                            R2
                  IF(IDICHR.GE.1) THEN
                    SJDIR_2=SJDIR_2+YLME(LF,MF)*ATTSE*MLIL0(2,MI,LMR)*
     1                              R2
                  ENDIF
C                  
C    Contribution of the absorber to TAU (initialization of SJDIF)
C
                  IF(I_TEST.EQ.2) GOTO 444
                  SL0DIF=ZEROC
                  DO L0=0,LME
                    IL0=L0*L0+L0+1
                    SL0DIF=SL0DIF+YLME(L0,0)*TAU(IL0,INDF,1)
                    DO M0=1,L0
                     IND01=IL0+M0
                     IND02=IL0-M0
                     SL0DIF=SL0DIF+(YLME(L0,M0)*
     1                              TAU(IND01,INDF,1)+
     2                              YLME(L0,-M0)*
     3                              TAU(IND02,INDF,1))
                    ENDDO
                  ENDDO
                  SJDIF_1=SJDIF_1+SL0DIF*MLIL0(1,MI,LMR)
                  IF(IDICHR.GE.1) THEN
                    SJDIF_2=SJDIF_2+SL0DIF*MLIL0(2,MI,LMR)
                  ENDIF
 444              CONTINUE
                ENDDO
              ENDDO
              SJDIF_1=SJDIF_1*ATTSE
              IF(IDICHR.GE.1) THEN
                SJDIF_2=SJDIF_2*ATTSE
              ENDIF
              IF(PHASE_TIMING) THEN
                CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                PHASE_DIRECT_SECONDS=PHASE_DIRECT_SECONDS+
     1          DBLE(PHASE_NOW-PHASE_TICK)/DBLE(PHASE_RATE)
              ENDIF
C
C    Loop over the last atom J encountered by the photoelectron 
C                  before escaping the solid
C
              IF(I_TEST.EQ.2) GOTO 111
              IF(PHASE_TIMING)
     1          CALL SYSTEM_CLOCK(COUNT=PHASE_SCATTER_START)
              IF(GPU_SCATTER_ACTIVE) THEN
                SJDIF_1=SJDIF_1+GPU_SCATTER_OUTPUT(1,MI)
                IF(IDICHR.GE.1) THEN
                  SJDIF_2=SJDIF_2+GPU_SCATTER_OUTPUT(2,MI)
                ENDIF
              ELSEIF(CPU_SCATTER_HOIST_ACTIVE) THEN
                SJDIF_1=SJDIF_1+SJDIF_MI_CACHE(1,MI)
                IF(IDICHR.GE.1) THEN
                  SJDIF_2=SJDIF_2+SJDIF_MI_CACHE(2,MI)
                ENDIF
              ELSE
              DO JTYP=2,N_PROT
               NBTYP=NATYP(JTYP)
               LMJ=LMAX(JTYP,JE)
               DO JNUM=1,NBTYP
                JATL=NCORR(JNUM,JTYP)
                ATT_M=ATT_CACHE(JATL)
C
                SLF_1=ZEROC
                SLF_2=ZEROC
                DO LF=LF1,LF2,ISTEP_LF
                 LR=1+(1+LF-LI)/2
                 LRR=3*(LR-1)
                 ILF=LF*LF+LF+1
                 DO MF=-LF,LF
                  MR=2+MF-MI
                  INDF=ILF+MF
                  IF((MF.LT.MI-1).OR.(MF.GT.MI+1)) GOTO 555
                  IF((INITL.EQ.0).AND.(MF.NE.MI)) GOTO 555
                  LMR=LRR+MR
                  SLJDIF=ZEROC
                  DO LJ=0,LMJ
                   ILJ=LJ*LJ+LJ+1
                   SMJDIF=YLMR_CACHE(LJ,0,JTYP)*TAU(ILJ,INDF,JATL)
                   IF(LJ.GT.0) THEN
                     DO MJ=1,LJ
                      INDJ1=ILJ+MJ
                      INDJ2=ILJ-MJ
                      SMJDIF=SMJDIF+(YLMR_CACHE(LJ,MJ,JTYP)*
     1                               TAU(INDJ1,INDF,JATL)+
     2                               YLMR_CACHE(LJ,-MJ,JTYP)*
     3                               TAU(INDJ2,INDF,JATL))
                     ENDDO
                   ENDIF  
                   SLJDIF=SLJDIF+SMJDIF
                  ENDDO
                  SLF_1=SLF_1+SLJDIF*MLIL0(1,MI,LMR)
                  IF(IDICHR.GE.1) THEN
                    SLF_2=SLF_2+SLJDIF*MLIL0(2,MI,LMR)
                  ENDIF
 555              CONTINUE
                 ENDDO
                ENDDO
                SJDIF_1=SJDIF_1+SLF_1*ATT_M
                IF(IDICHR.GE.1) THEN
                  SJDIF_2=SJDIF_2+SLF_2*ATT_M 
                ENDIF
C
C     End of the loops over the last atom J 
C
               ENDDO
              ENDDO
              ENDIF
              IF(PHASE_TIMING) THEN
                CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                PHASE_SCATTER_SECONDS=PHASE_SCATTER_SECONDS+
     1          DBLE(PHASE_NOW-PHASE_SCATTER_START)/
     2          DBLE(PHASE_RATE)
              ENDIF
C
C     Writing the amplitudes in file IOUT for APECS, or
C       in file IOUT2 for PhD (orientated orbitals' case)
C
 111          IF(PHASE_TIMING)
     1            CALL SYSTEM_CLOCK(COUNT=PHASE_TICK)
              IF(SPECTRO.EQ.'APC') THEN
                IF(I_TEST.EQ.2) SJDIF_1=SJDIR_1
                WRITE(IOUT,87) JFICH,JPLAN,JEMET,JE,J_FIXED,J_SCAN,
     1                       JEPS,JDIR,MI,SJDIR_1,SJDIF_1
                IF(IDICHR.GE.1) THEN
                  IF(I_TEST.EQ.2) SJDIF_2=SJDIR_2
                  WRITE(IOUT,87) JFICH,JPLAN,JEMET,JE,J_FIXED,J_SCAN,
     1                         JEPS,JDIR,MI,SJDIR_2,SJDIF_2
                ENDIF
              ELSE
                IF(I_MI.EQ.1) THEN
                  IF(I_TEST.EQ.2) SJDIF_1=SJDIR_1
                  IF(PARALLEL_DIRECTIONS.OR.PARALLEL_MI) THEN
                    WRITE(AMP_RECORD_1(MI,JDIR),87) JFICH,JPLAN,
     1                JEMET,JE,J_FIXED,J_SCAN,JEPS,JDIR,MI,SJDIR_1,
     2                SJDIF_1
                  ELSE
                    WRITE(IOUT2,87) JFICH,JPLAN,JEMET,JE,J_FIXED,
     1                J_SCAN,JEPS,JDIR,MI,SJDIR_1,SJDIF_1
                  ENDIF
                  IF(IDICHR.GE.1) THEN
                    IF(I_TEST.EQ.2) SJDIF_2=SJDIR_2
                    IF(PARALLEL_DIRECTIONS.OR.PARALLEL_MI) THEN
                      WRITE(AMP_RECORD_2(MI,JDIR),87) JFICH,JPLAN,
     1                  JEMET,JE,J_FIXED,J_SCAN,JEPS,JDIR,MI,SJDIR_2,
     2                  SJDIF_2
                    ELSE
                      WRITE(IOUT2,87) JFICH,JPLAN,JEMET,JE,J_FIXED,
     1                  J_SCAN,JEPS,JDIR,MI,SJDIR_2,SJDIF_2
                    ENDIF
                  ENDIF
                ENDIF
C
C     Computing the square modulus
C
                SMIDIF_1=SMIDIF_1+CABS(SJDIF_1)*CABS(SJDIF_1)
                SMIDIR_1=SMIDIR_1+CABS(SJDIR_1)*CABS(SJDIR_1)
                IF(IDICHR.GE.1) THEN
                  SMIDIF_2=SMIDIF_2+CABS(SJDIF_2)*CABS(SJDIF_2)
                  SMIDIR_2=SMIDIR_2+CABS(SJDIR_2)*CABS(SJDIR_2)
                ENDIF
              ENDIF
              IF(PHASE_TIMING) THEN
                CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
                PHASE_MI_POST_SECONDS=PHASE_MI_POST_SECONDS+
     1          DBLE(PHASE_NOW-PHASE_TICK)/DBLE(PHASE_RATE)
              ENDIF
C
C     End of the loop over MI
C
             ENDDO
C$OMP END PARALLEL DO
C
             IF(SPECTRO.EQ.'APC') GOTO 220
             IF(PARALLEL_DIRECTIONS) THEN
               DIR_SRDIR_1(JDIR)=SMIDIR_1
               DIR_SRDIF_1(JDIR)=SMIDIF_1
               DIR_SRDIR_2(JDIR)=SMIDIR_2
               DIR_SRDIF_2(JDIR)=SMIDIF_2
             ELSE
               SRDIR_1=SRDIR_1+SMIDIR_1
               SRDIF_1=SRDIF_1+SMIDIF_1
               IF(IDICHR.GE.1) THEN
                 SRDIR_2=SRDIR_2+SMIDIR_2
                 SRDIF_2=SRDIF_2+SMIDIF_2
               ENDIF
             ENDIF
 220         CONTINUE
C
C     End of the loop on the directions of the analyzer
C
             IF(PHASE_TIMING) THEN
               CALL SYSTEM_CLOCK(COUNT=PHASE_NOW)
               PHASE_DIRECTION_SECONDS=PHASE_DIRECTION_SECONDS+
     1         DBLE(PHASE_NOW-PHASE_DIR_START)/DBLE(PHASE_RATE)
               PHASE_DIRECTION_COUNT=PHASE_DIRECTION_COUNT+1
             ENDIF
            ENDDO
C$OMP END PARALLEL DO
            IF(PARALLEL_DIRECTIONS.OR.PARALLEL_MI) THEN
              IF(I_MI.EQ.1) THEN
                DO JDIR=1,NDIR
                  DO MI=-LI,LI
                    AMP_RECORD_LENGTH=LEN_TRIM(AMP_RECORD_1(MI,JDIR))
                    WRITE(IOUT2,'(A)')
     1                AMP_RECORD_1(MI,JDIR)(1:AMP_RECORD_LENGTH)
                    IF(IDICHR.GE.1) THEN
                      AMP_RECORD_LENGTH=
     1                  LEN_TRIM(AMP_RECORD_2(MI,JDIR))
                      WRITE(IOUT2,'(A)')
     1                  AMP_RECORD_2(MI,JDIR)(1:AMP_RECORD_LENGTH)
                    ENDIF
                  ENDDO
                ENDDO
                DEALLOCATE(AMP_RECORD_1,AMP_RECORD_2)
              ENDIF
            ENDIF
            IF(PARALLEL_DIRECTIONS) THEN
              DO JDIR=1,NDIR
                SRDIR_1=SRDIR_1+DIR_SRDIR_1(JDIR)
                SRDIF_1=SRDIF_1+DIR_SRDIF_1(JDIR)
                SRDIR_2=SRDIR_2+DIR_SRDIR_2(JDIR)
                SRDIF_2=SRDIF_2+DIR_SRDIF_2(JDIR)
              ENDDO
              DEALLOCATE(DIR_SRDIR_1,DIR_SRDIF_1,
     1                   DIR_SRDIR_2,DIR_SRDIF_2)
            ENDIF
C
            IF(SPECTRO.EQ.'APC') GOTO 221
            SEPSDIF_1=SEPSDIF_1+SRDIF_1*VKR*CFM/NDIR
            SEPSDIR_1=SEPSDIR_1+SRDIR_1*VKR*CFM/NDIR
            IF(IDICHR.GE.1) THEN
              SEPSDIF_2=SEPSDIF_2+SRDIF_2*VKR*CFM/NDIR
              SEPSDIR_2=SEPSDIR_2+SRDIR_2*VKR*CFM/NDIR
            ENDIF
 221        CONTINUE
C
C     End of the loop on the polarization 
C
           ENDDO
C
           SSETDIR_1=SSETDIR_1+SEPSDIR_1*W
           SSETDIF_1=SSETDIF_1+SEPSDIF_1*W
           IF(ICHKDIR.EQ.2) THEN
             IF(JSET.EQ.JREF) THEN
               SSET2DIR_1=SEPSDIR_1
               SSET2DIF_1=SEPSDIF_1
             ENDIF
           ENDIF
           IF(IDICHR.GE.1) THEN
             SSETDIR_2=SSETDIR_2+SEPSDIR_2*W
             SSETDIF_2=SSETDIF_2+SEPSDIF_2*W
             IF(ICHKDIR.EQ.2) THEN
               IF(JSET.EQ.JREF) THEN
                 SSET2DIR_2=SEPSDIR_2
                 SSET2DIF_2=SEPSDIF_2
               ENDIF
             ENDIF
           ENDIF
C
C     End of the loop on the set averaging 
C
           ENDDO
C
           IF(SPECTRO.EQ.'APC') GOTO 222
           IF(IDICHR.EQ.0) THEN
             IF(ISOM.EQ.2) THEN
              WRITE(IOUT,67) JPLAN,JFICH,DTHETAP,DPHIP,ECIN,
     1                       SSETDIR_1,SSETDIF_1 
              IF(ICHKDIR.EQ.2) THEN
               WRITE(IOUT,67) JPLAN,JFICH,DTHETAP,DPHIP,ECIN,
     1                        SSET2DIR_1,SSET2DIF_1 
              ENDIF
             ELSE
              WRITE(IOUT,67) JPLAN,JEMET,DTHETAP,DPHIP,ECIN,
     1                       SSETDIR_1,SSETDIF_1 
              IF(ICHKDIR.EQ.2) THEN
               WRITE(IOUT,67) JPLAN,JEMET,DTHETAP,DPHIP,ECIN,
     1                        SSET2DIR_1,SSET2DIF_1 
              ENDIF
             ENDIF
           ELSE
             IF(ISOM.EQ.2) THEN
              WRITE(IOUT,72) JPLAN,JFICH,DTHETAP,DPHIP,ECIN,
     1                       SSETDIR_1,SSETDIF_1,
     2                       SSETDIR_2,SSETDIF_2  
              IF(ICHKDIR.EQ.2) THEN
               WRITE(IOUT,72) JPLAN,JFICH,DTHETAP,DPHIP,ECIN,
     1                        SSET2DIR_1,SSET2DIF_1,
     2                        SSET2DIR_2,SSET2DIF_2  
              ENDIF
             ELSE
              WRITE(IOUT,72) JPLAN,JEMET,DTHETAP,DPHIP,ECIN,
     1                       SSETDIR_1,SSETDIF_1,SSETDIR_2,SSETDIF_2 
              IF(ICHKDIR.EQ.2) THEN
               WRITE(IOUT,72) JPLAN,JEMET,DTHETAP,DPHIP,ECIN,
     1                        SSET2DIR_1,SSET2DIF_1,
     2                        SSET2DIR_2,SSET2DIF_2  
              ENDIF
             ENDIF
           ENDIF
 222       CONTINUE
C
C     End of the loop on the scanned angle
C
          ENDDO
C
   8      CONTINUE
C
C     End of the loop on the fixed angle
C
         ENDDO
C
C     End of the loop on the energy
C
         CLOSE(IUI6)
        ENDDO
C
   3    CONTINUE
C
C     End of the loop on the emitters
C
       ENDDO
C
       GO TO 1                                                        
   5   IPLAN=JPLAN-1                                                  
       IJK=IJK+1                                                      
       IF((IJK.EQ.1).AND.(IPRINT.GT.0)) THEN          
         IF(I_TEST.NE.2) WRITE(IUO1,54) IPLAN                                            
       ENDIF                                                          
   1   CONTINUE
C
C     End of the loop on the planes
C
      ENDDO
C
      IF(ABS(I_EXT).GE.1) CLOSE(IUI6)
      IF((ISOM.EQ.0).OR.(JFICH.EQ.NFICHLEC)) WRITE(IOUT,*)
      IF(SPECTRO.EQ.'APC') CLOSE(IOUT)
      IF(SPECTRO.EQ.'APC') GOTO 7
c      IF(((NEMET.GT.1).OR.(NPLAN.GT.1)).AND.(ISOM.EQ.0)) THEN
      IF(((NEMET.GT.1).OR.(NPLAN.GT.0)).AND.(ISOM.EQ.0)) THEN
        NP=0
        CALL TREAT_PHD(ISOM,NFICHLEC,JFICH,NP)
      ENDIF
      IF(I_EXT.EQ.2) THEN
         CALL WEIGHT_SUM(ISOM,I_EXT,0,1)
      ENDIF
      GOTO 7
   6  WRITE(IUO1,55)
C
   9  FORMAT(9(2X,I1),2X,I2)  
  11  FORMAT(I4,2X,I4,2X,I4)
  12  FORMAT(2X,A3,11X,A13)
  13  FORMAT(6X,I1,1X,I3,2X,I4)
  14  FORMAT(6X,I1,1X,I3,3X,I3)
  19  FORMAT(2(2X,I1),1X,I2,6(2X,I1),2X,I2)  
  20  FORMAT(2(5X,F6.2,2X,F6.2),2X,I1)
  21  FORMAT(10X,E12.6,3X,E12.6)
  22  FORMAT(16X,'INTERNAL CALCULATION OF MEAN SQUARE DISPLACEMENTS',/,
     1       25X,' BY DEBYE UNCORRELATED MODEL:',/)
  23  FORMAT(21X,'ATOM TYPE ',I5,'  MSD = ',F8.6,' ANG**2')
  51  FORMAT(/////,2X,'******* PLANE NUMBER ',I3,' DOES NOT CONTAIN ',
     *'ANY ABSORBER OF TYPE ',I2,' *******')                                   
  52  FORMAT(/////,2X,'******* PLANE NUMBER ',I3,' POSITION OF ',
     1'THE ABSORBER : (',F6.3,',',F6.3,',',F6.3,') *******',/,2X,
     2'******* ',19X,'THIS ABSORBER IS OF TYPE ',I2,20X,' *******')          
  53  FORMAT(//,2X,'ORDER ',I2,'  TOTAL NUMBER OF PATHS     : ',F15.1,
     1             /,10X,'  EFFECTIVE NUMBER OF PATHS : ',F15.1,
     2             /,10X,'  MINIMAL INTENSITY         : ',E12.6,
     3             2X,'No OF THE PATH : ',F15.1,                         
     4             /,10X,'  MAXIMAL INTENSITY         : ',E12.6,
     5             2X,'No OF THE PATH : ',F15.1)                         
  54  FORMAT(//,7X,'DUE TO THE SIZE OF THE CLUSTER, THE SUMMATION',  
     *' HAS BEEN TRUNCATED TO THE ',I2,' TH PLANE') 
  55  FORMAT(///,12X,' <<<<<<<<<<  THIS VALUE OF ILPM IS NOT',
     *'AVAILABLE  >>>>>>>>>>')                                            
  56  FORMAT(4X,'LATTICE PARAMETER A = ',F6.3,' ANGSTROEMS',4X,      
     *'MEAN FREE PATH = ',F6.3,' * A',//)        
  57  FORMAT(25X,'CLUSTER RADIUS = ',F6.3,' *A')                  
  58  FORMAT(//,2X,'ORDER ',I2,'  TOTAL NUMBER OF PATHS     : ',I10,
     1             /,10X,'  EFFECTIVE NUMBER OF PATHS : ',I10,                
     2             /,10X,'  MINIMAL INTENSITY         : ',E12.6,
     3             2X,'No OF THE PATH : ',I10,                         
     4             /,10X,'  MAXIMAL INTENSITY         : ',E12.6,             
     5             2X,'No OF THE PATH : ',I10)                         
  59  FORMAT(//,15X,'THE SCATTERING DIRECTION IS GIVEN INSIDE ',   
     *'THE CRYSTAL')
  60  FORMAT(7X,'THE POSITIONS OF THE ATOMS ARE GIVEN WITH RESPECT ', 
     *'TO THE ABSORBER')                                                  
  61  FORMAT(///,4X,'..........  DIRECTION OF THE DETECTOR      : (',
     1      F6.3,',',F6.3,',',F6.3,    
     2       ')  ..........',/,16X,'DIRECTION OF THE LIGHT    ',     
     3       '     : (',F6.3,',',F6.3,',',F6.3,                                       
     4      ')',/,16X,'DIRECTION OF THE POLARIZATION  : (',     
     5      F6.3,',',F6.3,',',F6.3,')',/,16X,'ANALYZER.LIGHT       ',
     6       '          :        ',F7.4)                                       
  63  FORMAT(///,4X,'..........  DIRECTION OF THE DETECTOR      : (',
     1       F6.3,',',F6.3,',',F6.3,    
     2       ')  ..........',/,16X,'DIRECTION OF THE LIGHT    ',     
     3       '     : (',F6.3,',',F6.3,',',F6.3,')',/,16X,
     4       'ANALYZER.LIGHT               :        ',F7.4)    
  65  FORMAT(////,3X,'++++++++++++++++++',9X,     
     *'THETA = ',F6.2,' DEGREES',9X,'++++++++',      
     *'++++++++++',///)                                                  
  66  FORMAT(////,3X,'++++++++++++++++++',9X,     
     *'PHI = ',F6.2,' DEGREES',9X,'++++++++++',      
     *'++++++++++',///)                                                  
  67  FORMAT(2X,I3,2X,I2,2X,F6.2,2X,F6.2,2X,F8.2,2X,E12.6,
     1       2X,E12.6)
  68  FORMAT(10X,'  CUT-OFF INTENSITY       : ',E12.6)
  69  FORMAT(9X,I2,2X,E12.6,7X,E12.6,1X,F6.3,1X,10(I3,2X))
  70  FORMAT(2X,I2,2X,I10,7X,E12.6,2X,F6.3,7X,I2,7X,10(I3,2X))
  71  FORMAT(//,1X,'JDIF',4X,'No OF THE PATH',2X,
     1       'INTENSITY',3X,'LENGTH',4X,'ABSORBER',2X,
     2       'ORDER OF THE SCATTERERS',/)
  72  FORMAT(2X,I3,2X,I2,2X,F6.2,2X,F6.2,2X,F8.2,2X,E12.6,
     1       2X,E12.6,2X,E12.6,2X,E12.6)
  74  FORMAT(10X,'<===== NUMBER OF PATHS TOO LARGE FOR PRINTING ',
     1       '=====>')
  76  FORMAT(2X,I2,2X,E12.6,7X,E12.6,2X,F6.3,7X,I2,7X,10(I3,2X))
  77  FORMAT('   ')
  79  FORMAT(2X,I3,2X,I2,2X,I4,2X,I4,2X,I4)
  80  FORMAT(///) 
  81  FORMAT(//,1X,'RANK',1X,'ORDER',4X,'No PATH',3X,
     1       'INTENSITY',3X,'LENGTH',4X,'ABS',3X,
     2       'ORDER OF THE SCATTERERS',/)
  82  FORMAT(I3,4X,I2,1X,E12.6,3X,E12.6,2X,F6.3,4X,I2,4X,10(I3,1X))
  83  FORMAT(I3,4X,I2,1X,I10,3X,E12.6,2X,F6.3,4X,I2,4X,10(I3,1X))
  84  FORMAT(/////,18X,'THE ',I3,' MORE INTENSE PATHS BY DECREASING',
     1      ' ORDER :',/,24X,'(THE LENGTH IS GIVEN IN UNITS ',
     2      'OF A)')
  85  FORMAT(/////,25X,' PATHS USED IN THE CALCULATION : ',
     1       /,24X,'(THE LENGTH IS GIVEN IN UNITS OF A)')
  86  FORMAT(2X,I3,1X,I4,5X,F8.3,3X,F8.3,3X,E12.6)
  87  FORMAT(2X,I2,2X,I3,2X,I2,2X,I3,2X,I3,2X,I3,2X,I1,2X,I2,2X,I2,
     1       2X,E12.6,2X,E12.6,2X,E12.6,2X,E12.6)
  88  FORMAT(/,19X,'TILTED THETA =',F6.2,5X,'TILTED PHI =', 
     1         F6.2) 
  89  FORMAT(/,4X,'..........................................',
     1         '.....................................')
  90  FORMAT('MSSPEC_PHDDIF direct_s=',F9.3,
     1       ' precompute_s=',F9.3,' gpu_scatter_s=',F9.3,
     2       ' cpu_hoist_s=',F9.3,' scatter_s=',F9.3,
     3       ' mi_post_s=',F9.3,' harmonic_s=',F9.3,
     4       ' direction_s=',F9.3,' directions=',I0,
     5       ' call_s=',F9.3)
C
   7  IF(PHASE_TIMING) THEN
        CALL SYSTEM_CLOCK(COUNT=PHASE_END)
        PHASE_CALL_SECONDS=DBLE(PHASE_END-PHASE_START)/
     1                     DBLE(PHASE_RATE)
        WRITE(6,90) PHASE_DIRECT_SECONDS,PHASE_PRECOMP_SECONDS,
     1       PHASE_GPU_SCATTER_SECONDS,PHASE_CPU_HOIST_SECONDS,
     2       PHASE_SCATTER_SECONDS,PHASE_MI_POST_SECONDS,
     3       PHASE_HARMONIC_SECONDS,PHASE_DIRECTION_SECONDS,
     4       PHASE_DIRECTION_COUNT,PHASE_CALL_SECONDS
      ENDIF
      CALL PED_GPU_SCATTER_END()
      RETURN
C
      END
