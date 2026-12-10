C
C=======================================================================
C
C  DJPROF_MOD : DJMN2 call profiler (opt-in via MSSPEC_OMP_PROFILE=1).
C
C  Memory-group module (no OpenMP threadprivate, no TLS) so it compiles
C  before common_sub/djmn2.f in the R1 object split. Per-thread arrays
C  are indexed by omp_get_thread_num(), which equals OMP_TID inside the
C  parallel traversal. Profile only; no physics effect.
C
      MODULE DJPROF_MOD
        USE OMP_LIB
        IMPLICIT NONE
        INTEGER DJPROF_ON
        REAL(8), ALLOCATABLE :: DJPROF_TIME(:)
        INTEGER, ALLOCATABLE :: DJPROF_CALLS(:), DJPROF_UNIQ(:)
        INTEGER, ALLOCATABLE :: DJPROF_SAT(:)
        REAL(8), ALLOCATABLE :: DJPROF_PATHOP(:), DJPROF_MATDIF(:)
        INTEGER(8), ALLOCATABLE :: DJPROF_KEYHASH(:,:)
        INTEGER, PARAMETER :: DJPROF_KEYHASH_SZ = 16384
        DATA DJPROF_ON /0/
      CONTAINS
        SUBROUTINE DJPROF_INIT(nt)
C  Read MSSPEC_OMP_PROFILE once per FINDPATHS call; size per-thread
C  arrays and open-addressing tables (16384 slots/thread).
          INTEGER nt
          CHARACTER(LEN=8) buf
          INTEGER ln, st
          DJPROF_ON = 0
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_OMP_PROFILE',buf,ln,st)
          IF (st.EQ.0 .AND. ln.GE.1) THEN
            IF (buf(1:1).EQ.'1') DJPROF_ON = 1
          ENDIF
          IF (DJPROF_ON.EQ.0) RETURN
          IF (ALLOCATED(DJPROF_TIME)) THEN
            DEALLOCATE(DJPROF_TIME,DJPROF_CALLS,DJPROF_UNIQ,DJPROF_SAT,
     &                 DJPROF_KEYHASH,DJPROF_PATHOP,DJPROF_MATDIF)
          ENDIF
          ALLOCATE(DJPROF_TIME(0:nt-1),DJPROF_CALLS(0:nt-1))
          ALLOCATE(DJPROF_UNIQ(0:nt-1),DJPROF_SAT(0:nt-1))
          ALLOCATE(DJPROF_PATHOP(0:nt-1),DJPROF_MATDIF(0:nt-1))
          ALLOCATE(DJPROF_KEYHASH(DJPROF_KEYHASH_SZ,0:nt-1))
          DJPROF_TIME = 0.
          DJPROF_CALLS = 0
          DJPROF_UNIQ = 0
          DJPROF_SAT = 0
          DJPROF_PATHOP = 0.
          DJPROF_MATDIF = 0.
          DJPROF_KEYHASH = 0
        END SUBROUTINE DJPROF_INIT
        SUBROUTINE DJPROF_MARK(RBETA, LMAX)
C  One DJMN2 call: per-thread call count and per-thread count of
C  unique (angle-bits,LMAX) keys. Hash of the 64-bit pattern; open
C  addressing with linear probing. Oversaturation stops the unique
C  counter and flags SAT; counts become a lower bound.
          REAL RBETA
          INTEGER LMAX
          INTEGER(4) k4
          INTEGER(8) key, h
          INTEGER t, slot, probes
          IF (DJPROF_ON.EQ.0) RETURN
          t = OMP_GET_THREAD_NUM()
          DJPROF_CALLS(t) = DJPROF_CALLS(t) + 1
          k4 = TRANSFER(RBETA, k4)
          key = IEOR(INT(k4, KIND=8), ISHFT(INT(LMAX, KIND=8), 32))
          key = IEOR(key, ISHFT(key, -29))
          key = key * 6364136223846793005_8
          key = IEOR(key, ISHFT(key, -31))
          IF (DJPROF_SAT(t).EQ.1) RETURN
          h = ABS(key)
          slot = INT(MOD(h, INT(DJPROF_KEYHASH_SZ, KIND=8))) + 1
          probes = 0
 100     IF (DJPROF_KEYHASH(slot,t).EQ.key) RETURN
         IF (DJPROF_KEYHASH(slot,t).EQ.0) THEN
           DJPROF_KEYHASH(slot,t) = key
           DJPROF_UNIQ(t) = DJPROF_UNIQ(t) + 1
           RETURN
         ENDIF
         slot = slot + 1
         IF (slot.GT.DJPROF_KEYHASH_SZ) slot = 1
         probes = probes + 1
         IF (probes.LT.DJPROF_KEYHASH_SZ) GOTO 100
         DJPROF_SAT(t) = 1
        END SUBROUTINE DJPROF_MARK
        SUBROUTINE DJPROF_PATHOP_ADD(dt)
          REAL(8) dt
          INTEGER t
          IF (DJPROF_ON.EQ.0) RETURN
          t = OMP_GET_THREAD_NUM()
          DJPROF_PATHOP(t) = DJPROF_PATHOP(t) + dt
        END SUBROUTINE DJPROF_PATHOP_ADD
        SUBROUTINE DJPROF_MATDIF_ADD(dt)
          REAL(8) dt
          INTEGER t
          IF (DJPROF_ON.EQ.0) RETURN
          t = OMP_GET_THREAD_NUM()
          DJPROF_MATDIF(t) = DJPROF_MATDIF(t) + dt
        END SUBROUTINE DJPROF_MATDIF_ADD
        SUBROUTINE DJPROF_ADD_TIME(dt)
          REAL(8) dt
          INTEGER t
          IF (DJPROF_ON.EQ.0) RETURN
          t = OMP_GET_THREAD_NUM()
          DJPROF_TIME(t) = DJPROF_TIME(t) + dt
        END SUBROUTINE DJPROF_ADD_TIME
        SUBROUTINE DJPROF_REPORT()
C  Machine-readable OMPPROF djmn2 lines on unit 6.
          INTEGER t, nt
          INTEGER(8) tcall, tuniq
          INTEGER tsat
          REAL(8) tsec
          IF (DJPROF_ON.EQ.0) RETURN
          nt = SIZE(DJPROF_CALLS)
          tcall = SUM(DJPROF_CALLS)
          tuniq = SUM(DJPROF_UNIQ)
          tsat = SUM(DJPROF_SAT)
          tsec = SUM(DJPROF_TIME)
          WRITE(6,9201) tcall, tuniq, tsat, tsec
          WRITE(6,9203) SUM(DJPROF_PATHOP), SUM(DJPROF_MATDIF)
          DO t = 0, nt-1
            IF (DJPROF_CALLS(t).GT.0) WRITE(6,9202)
     &          t, DJPROF_TIME(t), DJPROF_CALLS(t), DJPROF_UNIQ(t),
     &          DJPROF_SAT(t)
          ENDDO
          FLUSH(6)
 9201     FORMAT('OMPPROF djmn2 calls/uniq/sat/sec ',
     &          I12,1X,I12,1X,I4,1X,F12.4)
 9202     FORMAT('OMPPROF djmn2thr ',
     &          I3,1X,F10.4,1X,I12,1X,I12,1X,I1)
 9203     FORMAT('OMPPROF pathop_sec/matdif_sec ',2(F10.4,1X))
        END SUBROUTINE DJPROF_REPORT
      END MODULE DJPROF_MOD
C
