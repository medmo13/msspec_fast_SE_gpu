C
C=======================================================================
C
C  OMP_SE_MOD : OpenMP support for the series-expansion traversal.
C
C  Design (validated by audit, Sep 2026):
C  - TAU_BUF  : per-thread TAU accumulation (4th dim = thread id).
C               Summed into TAU after the parallel region. TAU is only
C               ever incremented (never read) inside PATHOP, so the sum
C               is exact up to FP-addition order (rel ~1e-12).
C  - Snapshot : master traversal scratch copied to threadprivate module
C               copies at region entry (serial semantics per thread).
C  - OMP_TID  : threadprivate current-thread index (PATHOP TAU slot).
C  - NPATH/NPATH2/FMIN/FMAX/leaderboard stay SHARED: counters via
C    !$omp atomic, extrema+leaderboard inside !$omp critical (report-only
C    ordering effects; IUO1 listing is not parsed by SpecIO).
C
      MODULE OMP_SE_MOD
        USE DIM_MOD
        IMPLICIT NONE
        INTEGER OMP_NT
        INTEGER OMP_TID
        COMPLEX, ALLOCATABLE :: TAU_BUF(:,:,:,:)
        INTEGER, ALLOCATABLE :: SIT0(:), SIN0(:)
        INTEGER SIJ0, SNTHOF
        COMPLEX, ALLOCATABLE :: SCEX0(:), SCEXDW0(:)
        REAL, ALLOCATABLE :: SDW0(:)
        REAL, ALLOCATABLE :: SUJ20(:)
        COMPLEX, ALLOCATABLE :: STLT0(:,:,:,:)
        REAL, ALLOCATABLE :: SFMIN0(:), SFMAX0(:)
        REAL, ALLOCATABLE :: FMIN_T(:,:), FMAX_T(:,:)
        REAL, ALLOCATABLE :: FMB_T(:,:), PAB_T(:,:), DMB_T(:,:)
        INTEGER, ALLOCATABLE :: JONB_T(:,:)
        INTEGER, ALLOCATABLE :: JPONB_T(:,:,:)
        INTEGER, ALLOCATABLE :: NUSE_T(:)
        INTEGER, ALLOCATABLE :: ST_NCNT_T(:)
C  --- profiling (opt-in, MSSPEC_OMP_PROFILE=1). Report only; no effect
C  --- on any number the physics uses.
        INTEGER PROF_ON
        INTEGER PROF_NPAIR, PROF_NT, PROF_THUSED
        REAL(8) PROF_T0, PROF_WALL, PROF_SUM
        REAL(8), ALLOCATABLE :: PROF_JOB(:), PROF_JOBCNT(:)
        REAL(8), ALLOCATABLE :: PROF_JSTART(:)
        REAL(8), ALLOCATABLE :: PROF_TBUSY(:), PROF_TPATH(:)
        INTEGER, ALLOCATABLE :: PROF_JOWNER(:)
        DATA PROF_ON /0/
!$omp threadprivate(OMP_TID)
      CONTAINS
        SUBROUTINE OMP_SE_PROF_INIT(npair,nt)
C  Read MSSPEC_OMP_PROFILE once per FINDPATHS call and size the arrays.
          USE OMP_LIB
          USE DJPROF_MOD
          INTEGER npair, nt
          CHARACTER(LEN=8) buf
          INTEGER ln, st
          PROF_ON = 0
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_OMP_PROFILE',buf,ln,st)
          IF (st.EQ.0 .AND. ln.GE.1) THEN
            IF (buf(1:1).EQ.'1') PROF_ON = 1
          ENDIF
          CALL DJPROF_INIT(nt)
          IF (PROF_ON.EQ.0) RETURN
          PROF_NPAIR = npair
          PROF_NT = nt
          IF (ALLOCATED(PROF_JOB)) DEALLOCATE(PROF_JOB,PROF_JOBCNT,
     &        PROF_TBUSY,PROF_TPATH,PROF_JOWNER,PROF_JSTART)
          ALLOCATE(PROF_JOB(npair),PROF_JOBCNT(npair))
          ALLOCATE(PROF_JSTART(npair))
          ALLOCATE(PROF_JOWNER(npair))
          ALLOCATE(PROF_TBUSY(0:nt-1),PROF_TPATH(0:nt-1))
          PROF_JOB = 0.
          PROF_JOBCNT = 0.
          PROF_JOWNER = -1
          PROF_JSTART = 0.
          PROF_TBUSY = 0.
          PROF_TPATH = 0.
          PROF_THUSED = 0
          PROF_T0 = OMP_GET_WTIME()
          WRITE(6,9109)
 9109     FORMAT('OMPPROF build 2026-11-16-OMP_SE_MOD-v4-PATHFAREASON')
        END SUBROUTINE OMP_SE_PROF_INIT
        SUBROUTINE OMP_SE_PROF_JOB(KK, t0, npaths)
C  One job done: wall time and paths for job KK, and per-thread busy.
          USE OMP_LIB
          INTEGER KK, npaths
          REAL(8) t0, dt
          IF (PROF_ON.EQ.0) RETURN
          dt = OMP_GET_WTIME() - t0
          PROF_JOB(KK) = dt
          PROF_JOBCNT(KK) = DBLE(npaths)
          PROF_JOWNER(KK) = OMP_TID
          PROF_TBUSY(OMP_TID) = PROF_TBUSY(OMP_TID) + dt
          PROF_TPATH(OMP_TID) = PROF_TPATH(OMP_TID) + DBLE(npaths)
        END SUBROUTINE OMP_SE_PROF_JOB
        SUBROUTINE OMP_SE_PROF_REPORT()
C  One machine-readable line per section on unit 6, prefixed OMPPROF.
          USE DIM_MOD
          USE OMP_LIB
          USE DJPROF_MOD
          USE DJCACHE_MOD
          INTEGER k, t, nu
          REAL(8) tot, tmax, tmin, tsum, imbal, mb
          REAL(8), ALLOCATABLE :: TMP(:)
          IF (PROF_ON.EQ.0) RETURN
          mb = 8.*SIZE(TAU_BUF)/1048576.
          tot = 0.
          DO k = 1, PROF_NPAIR
            tot = tot + PROF_JOB(k)
          ENDDO
          ALLOCATE(TMP(0:PROF_NT-1))
          TMP = PROF_TBUSY
          tmax = 0.
          tmin = 1.E30
          DO t = 0, PROF_NT-1
            tmax = MAX(tmax,PROF_TBUSY(t))
            tmin = MIN(tmin,PROF_TBUSY(t))
          ENDDO
          tsum = 0.
          DO t = 0, PROF_NT-1
            tsum = tsum + PROF_TBUSY(t)
          ENDDO
          nu = 0
          DO t = 0, PROF_NT-1
            IF (PROF_TBUSY(t).GT.0.) nu = nu + 1
          ENDDO
          imbal = 0.
          IF (tmax.GT.0.) imbal = 1. - (tsum/MAX(1,nu))/tmax
          WRITE(6,9101) PROF_NPAIR, PROF_NT, nu
          WRITE(6,9102) PROF_WALL, tot, tmax, tmin
          WRITE(6,9103) PROF_SUM, PROF_WALL-tmax, imbal
          WRITE(6,9104) mb
          DO t = 0, PROF_NT-1
            WRITE(6,9105) t, PROF_TBUSY(t), PROF_TPATH(t)
          ENDDO
          DO k = 1, PROF_NPAIR
            WRITE(6,9107) k, PROF_JSTART(k), PROF_JOB(k),
     &        PROF_JOBCNT(k), PROF_JOWNER(k)
          ENDDO
          CALL DJPROF_REPORT()
          CALL DJCACHE_REPORT()
          DEALLOCATE(TMP)
          FLUSH(6)
 9101     FORMAT('OMPPROF size npair/nt/used ',3(I8,1X))
 9102     FORMAT('OMPPROF wall/jobsum/tbusy_max/tbusy_min ',4(F12.4,1X))
 9103     FORMAT('OMPPROF sumtau/idle_tail/imbalance ',3(F10.4,1X))
 9104     FORMAT('OMPPROF taubuf_mb ',F10.3)
 9105     FORMAT('OMPPROF thr ',I5,2(1X,F14.5))
 9106     FORMAT('OMPPROF job ',I5,2(1X,F12.5),1X,I5)
 9107     FORMAT('OMPPROF job ',I5,3(1X,F12.5),1X,I5)
        END SUBROUTINE OMP_SE_PROF_REPORT
        SUBROUTINE OMP_SE_ALLOC(nt)
          USE DIM_MOD
          USE DJCACHE_MOD
          INTEGER nt
          LOGICAL redo
          redo = .FALSE.
          IF (.NOT.ALLOCATED(TAU_BUF)) THEN
            redo = .TRUE.
          ELSE IF (SIZE(TAU_BUF,4).NE.nt) THEN
            redo = .TRUE.
          ELSE IF (SIZE(TAU_BUF,1).NE.LINMAX) THEN
            redo = .TRUE.
          ELSE IF (SIZE(TAU_BUF,3).NE.NATCLU_M) THEN
            redo = .TRUE.
          ENDIF
          IF (redo) THEN
            IF (ALLOCATED(TAU_BUF)) DEALLOCATE(TAU_BUF)
            ALLOCATE(TAU_BUF(LINMAX,LINFMAX,NATCLU_M,0:nt-1))
            OMP_NT = nt
          ENDIF
          IF (.NOT.ALLOCATED(SIT0)) THEN
            ALLOCATE(SIT0(0:NDIF_M))
            ALLOCATE(SIN0(0:NDIF_M))
            ALLOCATE(SCEX0(0:NDIF_M))
            ALLOCATE(SCEXDW0(0:NDIF_M))
            ALLOCATE(SDW0(0:NDIF_M))
            ALLOCATE(SUJ20(NATM))
            ALLOCATE(STLT0(0:NT_M,4,NATM,NE_M))
            ALLOCATE(SFMIN0(0:NDIF_M))
            ALLOCATE(SFMAX0(0:NDIF_M))
          ENDIF
          IF (.NOT.ALLOCATED(FMIN_T)) THEN
            ALLOCATE(FMIN_T(0:NDIF_M,0:nt-1))
            ALLOCATE(FMAX_T(0:NDIF_M,0:nt-1))
          ELSE IF (SIZE(FMIN_T,2).NE.nt) THEN
            DEALLOCATE(FMIN_T)
            DEALLOCATE(FMAX_T)
            ALLOCATE(FMIN_T(0:NDIF_M,0:nt-1))
            ALLOCATE(FMAX_T(0:NDIF_M,0:nt-1))
          ENDIF
          CALL DJCACHE_INIT(nt)
          IF (.NOT.ALLOCATED(FMB_T)) THEN
            ALLOCATE(FMB_T(NPATH_M,0:nt-1))
            ALLOCATE(PAB_T(NPATH_M,0:nt-1))
            ALLOCATE(DMB_T(NPATH_M,0:nt-1))
            ALLOCATE(JONB_T(NPATH_M,0:nt-1))
            ALLOCATE(JPONB_T(NPATH_M,NDIF_M,0:nt-1))
            ALLOCATE(NUSE_T(0:nt-1))
            ALLOCATE(ST_NCNT_T(0:nt-1))
          ELSE IF (SIZE(FMB_T,2).NE.nt) THEN
            DEALLOCATE(FMB_T)
            DEALLOCATE(PAB_T)
            DEALLOCATE(DMB_T)
            DEALLOCATE(JONB_T)
            DEALLOCATE(JPONB_T)
            DEALLOCATE(NUSE_T)
            DEALLOCATE(ST_NCNT_T)
            ALLOCATE(FMB_T(NPATH_M,0:nt-1))
            ALLOCATE(PAB_T(NPATH_M,0:nt-1))
            ALLOCATE(DMB_T(NPATH_M,0:nt-1))
            ALLOCATE(JONB_T(NPATH_M,0:nt-1))
            ALLOCATE(JPONB_T(NPATH_M,NDIF_M,0:nt-1))
            ALLOCATE(NUSE_T(0:nt-1))
            ALLOCATE(ST_NCNT_T(0:nt-1))
          ENDIF
        END SUBROUTINE OMP_SE_ALLOC
        SUBROUTINE OMP_SE_SNAP()
          USE PATH_MOD
          USE TESTPA_MOD
          USE VARIA_MOD
          USE DEBWAL_MOD
          USE TLDW_MOD
          USE EXTREM_MOD
          IF (.NOT.ALLOCATED(SIT0)) THEN
            ALLOCATE(SIT0(0:NDIF_M))
            ALLOCATE(SIN0(0:NDIF_M))
            ALLOCATE(SCEX0(0:NDIF_M))
            ALLOCATE(SCEXDW0(0:NDIF_M))
            ALLOCATE(SDW0(0:NDIF_M))
            ALLOCATE(SUJ20(NATM))
            ALLOCATE(STLT0(0:NT_M,4,NATM,NE_M))
            ALLOCATE(SFMIN0(0:NDIF_M))
            ALLOCATE(SFMAX0(0:NDIF_M))
          ENDIF
          SIT0 = IT
          SIN0 = IN
          SIJ0 = IJ
          SNTHOF = NTHOF
          SCEX0 = CEX
          SCEXDW0 = CEXDW
          SDW0 = DW
          SUJ20 = UJ2
          STLT0 = TLT
          SFMIN0 = FMIN
          SFMAX0 = FMAX
        END SUBROUTINE OMP_SE_SNAP
        SUBROUTINE OMP_SE_THREAD_INIT(tid)
          USE OMP_LIB
          USE PATH_MOD
          USE TESTPA_MOD
          USE VARIA_MOD
          USE ROT_MOD
          USE SCATMAT_MOD
          USE LBD_MOD
          USE DEBWAL_MOD
          USE TLDW_MOD
          USE TESTS_MOD
          USE STAGE_MOD
          INTEGER tid
          INTEGER JP
          CALL ALLOC_TESTPA()
          CALL ALLOC_VARIA()
          CALL ALLOC_ROT()
          CALL ALLOC_SCATMAT()
          CALL ALLOC_LBD()
          CALL ALLOC_DEBWAL()
          CALL ALLOC_TLDW()
          CALL STAGE_THREAD_INIT()
          IT = SIT0
          IN = SIN0
          IJ = SIJ0
          NTHOF = SNTHOF
          CEX = SCEX0
          CEXDW = SCEXDW0
          DW = SDW0
          UJ2 = SUJ20
          TLT = STLT0
          OMP_TID = tid
          ST_BASE = tid*ST_CHUNK
          ST_NPATH = 0
          TAU_BUF(:,:,:,tid) = (0.,0.)
          FMIN_T(:,tid) = SFMIN0
          FMAX_T(:,tid) = SFMAX0
          IF (NPATHP.GT.0) THEN
            DO JP=1,NPATHP-1
              FMB_T(JP,tid)=0.
              PAB_T(JP,tid)=0.
              JONB_T(JP,tid)=0
            ENDDO
            FMB_T(NPATHP,tid)=-1.
            PAB_T(NPATHP,tid)=0.
            JONB_T(NPATHP,tid)=0
            NUSE_T(tid)=0
          ENDIF
          ST_NCNT_T(tid) = 0
        END SUBROUTINE OMP_SE_THREAD_INIT
        SUBROUTINE OMP_SE_SUMTAU(TAU)
          USE DIM_MOD
          COMPLEX TAU(LINMAX,LINFMAX,NATCLU_M)
          INTEGER t
          TAU = (0.,0.)
          DO t = 0, OMP_NT-1
            TAU = TAU + TAU_BUF(:,:,:,t)
          ENDDO
        END SUBROUTINE OMP_SE_SUMTAU
        SUBROUTINE OMP_SE_MERGE_EXTREM()
C  Exact min/max merge of per-thread extrema into FMIN/FMAX.
          USE DIM_MOD
          USE EXTREM_MOD
          INTEGER JD, t
          DO JD = 0, NDIF_M
            FMIN(JD) = FMIN_T(JD,0)
            FMAX(JD) = FMAX_T(JD,0)
            DO t = 1, OMP_NT-1
              FMIN(JD) = AMIN1(FMIN(JD),FMIN_T(JD,t))
              FMAX(JD) = AMAX1(FMAX(JD),FMAX_T(JD,t))
            ENDDO
          ENDDO
        END SUBROUTINE OMP_SE_MERGE_EXTREM
        SUBROUTINE OMP_SE_MERGE_BOARD()
C  Exact k-way merge of per-thread leaderboards (each sorted
C  descending by intensity) into the shared top-NPATHP board.
          USE DIM_MOD
          USE TESTS_MOD
          USE PRINTP_MOD
          INTEGER t, JP, KD, best
          INTEGER, ALLOCATABLE :: PTR(:)
          REAL bmax
          IF (NPATHP.LE.0) RETURN
          ALLOCATE(PTR(0:OMP_NT-1))
          DO t = 0, OMP_NT-1
            PTR(t) = 1
          ENDDO
          DO JP = 1, NPATHP
            bmax = -1.
            best = -1
            DO t = 0, OMP_NT-1
              IF (PTR(t).LE.NUSE_T(t)) THEN
                IF (FMB_T(PTR(t),t).GT.bmax) THEN
                  bmax = FMB_T(PTR(t),t)
                  best = t
                ENDIF
              ENDIF
            ENDDO
            IF (best.LT.0) THEN
              FMN(JP) = 0.
              JON(JP) = 0
              PATH(JP) = 0.
              DMN(JP) = 0.
            ELSE
              FMN(JP) = FMB_T(PTR(best),best)
              JON(JP) = JONB_T(PTR(best),best)
              PATH(JP) = PAB_T(PTR(best),best)
              DMN(JP) = DMB_T(PTR(best),best)
              DO KD = 1, NDIF_M
                JPON(JP,KD) = JPONB_T(PTR(best),KD,best)
              ENDDO
              PTR(best) = PTR(best) + 1
            ENDIF
          ENDDO
          DEALLOCATE(PTR)
        END SUBROUTINE OMP_SE_MERGE_BOARD
        SUBROUTINE OMP_SE_SUMSTAGE()
C  Total staged-path count into ST_NTOTAL (report only).
          USE STAGE_MOD
          INTEGER t
          ST_NTOTAL = 0
          DO t = 0, OMP_NT-1
            ST_NTOTAL = ST_NTOTAL + ST_NCNT_T(t)
          ENDDO
        END SUBROUTINE OMP_SE_SUMSTAGE
        SUBROUTINE OMP_SE_NTHOF_INC()
C  Path-local forward-scatter counter (threadprivate NTHOF).
          USE PATH_MOD
          NTHOF = NTHOF + 1
        END SUBROUTINE OMP_SE_NTHOF_INC
        SUBROUTINE OMP_SE_NTHOF_DEC()
          USE PATH_MOD
          NTHOF = NTHOF - 1
        END SUBROUTINE OMP_SE_NTHOF_DEC
      END MODULE OMP_SE_MOD
C
