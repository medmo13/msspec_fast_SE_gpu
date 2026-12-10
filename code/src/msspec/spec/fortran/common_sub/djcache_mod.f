C
C=======================================================================
C
C  DJCACHE_MOD : thread-local cache for DJMN2 Wigner rotation matrices.
C
C  Every path touching the same scatterer pair recomputes the identical
C  R matrix (99.9% of DJMN2 calls in the 50-atom Al order-3 benchmark
C  hit one of 111 distinct (RBETA,LMAX,ISWITCH) keys). Each thread keeps
C  a private hash table of packed |M|<=L matrix balls, so there is no
C  shared state, no atomics, and no critical section. Cached values are
C  bit-identical copies of what DJMN2 would have written.
C
C  Opt-in via MSSPEC_DJCACHE=1 (default off). Pack layout:
C    BASE(L) = L*(2*L-1)*(2*L+1)/3   (start of ball L)
C    elem(L,M2,M1) = BASE(L) + (M2+L)*(2L+1) + (M1+L)
C  Only |M1|,|M2| <= L elements exist, exactly the elements DJMN2 writes.
C  Saturation policy: if the table is full, DJCACHE_PUT drops the insert
C  and the caller computes directly. Nothing is ever overwritten and DJMN2
C  never spins. Unique keys beyond capacity simply run uncached.
C
      MODULE DJCACHE_MOD
        USE DIM_MOD, ONLY: NL_M
        USE OMP_LIB
        IMPLICIT NONE
        INTEGER DJCACHE_ON
        INTEGER, PARAMETER :: DJCACHE_SZ = 128
        REAL, ALLOCATABLE :: DJCACHE_VAL(:,:,:)
C  Key = full bit pattern of RBETA in NK 32-bit words (NK=1 for single,
C  2 for -fdefault-real-8), so a REAL*8 key is never truncated.
        INTEGER, PARAMETER :: DJCACHE_NK = STORAGE_SIZE(1.0)/32
        INTEGER(4), ALLOCATABLE :: DJCACHE_KEYA(:,:,:)
        INTEGER, ALLOCATABLE :: DJCACHE_KEYL(:,:)
        INTEGER, ALLOCATABLE :: DJCACHE_KEYS(:,:)
        INTEGER, ALLOCATABLE :: DJCACHE_USED(:,:)
        INTEGER, ALLOCATABLE :: DJCACHE_BASE(:)
        INTEGER, ALLOCATABLE :: DJCACHE_HIT(:)
        INTEGER, ALLOCATABLE :: DJCACHE_MISS(:)
        INTEGER, ALLOCATABLE :: DJCACHE_DROP(:)
        INTEGER DJCACHE_MAXPACK
        DATA DJCACHE_ON /0/
      CONTAINS
        SUBROUTINE DJCACHE_INIT(nt)
C  Called from OMP_SE_ALLOC once per FINDPATHS call, before the region.
          INTEGER nt
          CHARACTER(LEN=8) buf
          INTEGER ln, st, L
          DOUBLE PRECISION need, limit
          CHARACTER(LEN=16) bufl
          INTEGER lnl, stl, ios
          DJCACHE_ON = 1
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_DJCACHE',buf,ln,st)
          IF (st.EQ.0 .AND. ln.GE.1) THEN
            IF (buf(1:1).EQ.'0') DJCACHE_ON = 0
          ENDIF
          IF (DJCACHE_ON.EQ.0) RETURN
          IF (ALLOCATED(DJCACHE_VAL)) THEN
            DEALLOCATE(DJCACHE_VAL,DJCACHE_KEYA,DJCACHE_KEYL,
     &                DJCACHE_KEYS,DJCACHE_USED,DJCACHE_BASE,
     &                DJCACHE_HIT,DJCACHE_MISS,DJCACHE_DROP)
          ENDIF
          ALLOCATE(DJCACHE_BASE(0:NL_M))
          DJCACHE_BASE(0) = 0
          DO L = 1, NL_M
            DJCACHE_BASE(L) = L*(2*L-1)*(2*L+1)/3
          ENDDO
          DJCACHE_MAXPACK = DJCACHE_BASE(NL_M)
C  Memory guard: predicted footprint must fit the budget, else
C  disable the cache for this call (compute directly).
          need = DBLE(DJCACHE_MAXPACK) * 4.0 * DBLE(DJCACHE_SZ)
     &          * DBLE(nt)
          limit = 1.5E9
          CALL GET_ENVIRONMENT_VARIABLE('MSSPEC_DJCACHE_MAXBYTES',
     &        bufl,lnl,stl)
          IF (stl.EQ.0 .AND. lnl.GE.1) THEN
            READ(bufl,*,IOSTAT=ios) limit
          ENDIF
          IF (need.GT.limit) THEN
            WRITE(6,9304) need, limit
 9304       FORMAT('DJCACHE disabled: predicted ',F10.0,' bytes',
     &            ' > MSSPEC_DJCACHE_MAXBYTES ',F10.0)
            DJCACHE_ON = 0
            RETURN
          ENDIF
          ALLOCATE(DJCACHE_VAL(DJCACHE_MAXPACK,DJCACHE_SZ,0:nt-1))
          ALLOCATE(DJCACHE_KEYA(DJCACHE_NK,DJCACHE_SZ,0:nt-1))
          ALLOCATE(DJCACHE_KEYL(DJCACHE_SZ,0:nt-1))
          ALLOCATE(DJCACHE_KEYS(DJCACHE_SZ,0:nt-1))
          ALLOCATE(DJCACHE_USED(DJCACHE_SZ,0:nt-1))
          ALLOCATE(DJCACHE_HIT(0:nt-1),DJCACHE_MISS(0:nt-1),
     &            DJCACHE_DROP(0:nt-1))
          DJCACHE_USED = 0
          DJCACHE_HIT = 0
          DJCACHE_MISS = 0
          DJCACHE_DROP = 0
          WRITE(6,9301) NL_M, DJCACHE_MAXPACK, nt, DJCACHE_SZ,
     &        need
 9301     FORMAT('DJCACHE init nlmax=',I5,' maxpack=',I10,
     &          ' threads=',I3,' slots=',I4,' need_bytes=',F12.0)
        END SUBROUTINE DJCACHE_INIT
        SUBROUTINE DJCACHE_SLOT(RBETA, LMAX, ISWITCH, t, slot)
C  Shared start position for get/put probes (same hash).
          REAL RBETA
          INTEGER LMAX, ISWITCH, t, slot
          INTEGER(4) k4(DJCACHE_NK)
          INTEGER(8) h
          INTEGER i
          k4 = TRANSFER(RBETA, k4)
          h = INT(k4(1), KIND=8)
          DO i = 2, DJCACHE_NK
            h = IEOR(h, ISHFT(INT(k4(i), KIND=8), 13*(i-1)))
          ENDDO
          h = IEOR(h, ISHFT(INT(LMAX, KIND=8), 32))
          h = IEOR(h, ISHFT(INT(ISWITCH, KIND=8), 40))
          h = IEOR(h, ISHFT(h, -29))
          h = h * 6364136223846793005_8
          h = IEOR(h, ISHFT(h, -31))
          slot = INT(MOD(ABS(h), INT(DJCACHE_SZ, KIND=8))) + 1
        END SUBROUTINE DJCACHE_SLOT
        SUBROUTINE DJCACHE_GET(RBETA, LMAX, ISWITCH, R, FOUND)
C  Fill R from the packed ball if the key is present.
          REAL RBETA
          INTEGER LMAX, ISWITCH
          REAL R(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
          LOGICAL FOUND
          INTEGER t, slot, L, M2, M1, p, base, i1, i2
          INTEGER(4) k4(DJCACHE_NK)
          IF (DJCACHE_ON.EQ.0) THEN
            FOUND = .FALSE.
            RETURN
          ENDIF
          t = OMP_GET_THREAD_NUM()
          k4 = TRANSFER(RBETA, k4)
          CALL DJCACHE_SLOT(RBETA, LMAX, ISWITCH, t, slot)
          DO p = 1, DJCACHE_SZ
            IF (DJCACHE_USED(slot,t).EQ.0) GOTO 200
            IF (ALL(DJCACHE_KEYA(:,slot,t).EQ.k4) .AND.
     &         DJCACHE_KEYL(slot,t).EQ.LMAX .AND.
     &         DJCACHE_KEYS(slot,t).EQ.ISWITCH) GOTO 100
            slot = slot + 1
            IF (slot.GT.DJCACHE_SZ) slot = 1
          ENDDO
 200      DJCACHE_MISS(t) = DJCACHE_MISS(t) + 1
          FOUND = .FALSE.
          RETURN
 100      DO L = 0, LMAX
            i1 = 2*L+1
            base = DJCACHE_BASE(L)
            DO M2 = -L, L
              i2 = base + (M2+L)*i1
              DO M1 = -L, L
                R(M2,M1,L) = DJCACHE_VAL(i2+M1+L+1, slot, t)
              ENDDO
            ENDDO
          ENDDO
          DJCACHE_HIT(t) = DJCACHE_HIT(t) + 1
          FOUND = .TRUE.
        END SUBROUTINE DJCACHE_GET
        SUBROUTINE DJCACHE_PUT(RBETA, LMAX, ISWITCH, R)
          REAL RBETA
          INTEGER LMAX, ISWITCH
          REAL R(1-NL_M:NL_M-1,1-NL_M:NL_M-1,0:NL_M-1)
          INTEGER t, slot, start, L, M2, M1, p, base, i1, i2
          INTEGER(4) k4(DJCACHE_NK)
          IF (DJCACHE_ON.EQ.0) RETURN
          t = OMP_GET_THREAD_NUM()
          k4 = TRANSFER(RBETA, k4)
          CALL DJCACHE_SLOT(RBETA, LMAX, ISWITCH, t, start)
          slot = start
          DO p = 1, DJCACHE_SZ
            IF (DJCACHE_USED(slot,t).EQ.0) GOTO 300
            slot = slot + 1
            IF (slot.GT.DJCACHE_SZ) slot = 1
          ENDDO
C  Table full: drop the insert, caller keeps the freshly computed R.
          DJCACHE_DROP(t) = DJCACHE_DROP(t) + 1
          RETURN
 300      DJCACHE_USED(slot,t) = 1
          DJCACHE_KEYA(:,slot,t) = k4
          DJCACHE_KEYL(slot,t) = LMAX
          DJCACHE_KEYS(slot,t) = ISWITCH
          DO L = 0, LMAX
            i1 = 2*L+1
            base = DJCACHE_BASE(L)
            DO M2 = -L, L
              i2 = base + (M2+L)*i1
              DO M1 = -L, L
                DJCACHE_VAL(i2+M1+L+1, slot, t) = R(M2,M1,L)
              ENDDO
            ENDDO
          ENDDO
        END SUBROUTINE DJCACHE_PUT
        SUBROUTINE DJCACHE_REPORT()
          INTEGER t, nt
          INTEGER(8) th, tm, te
          IF (DJCACHE_ON.EQ.0) RETURN
          nt = SIZE(DJCACHE_HIT)
          th = SUM(DJCACHE_HIT)
          tm = SUM(DJCACHE_MISS)
          te = SUM(DJCACHE_DROP)
          WRITE(6,9302) th, tm, te
          DO t = 0, nt-1
            IF (DJCACHE_HIT(t)+DJCACHE_MISS(t).GT.0) WRITE(6,9303)
     &        t, DJCACHE_HIT(t), DJCACHE_MISS(t), DJCACHE_DROP(t)
          ENDDO
          FLUSH(6)
 9302     FORMAT('DJCACHEPROF hits/miss/drop ',
     &          I12,1X,I12,1X,I10)
 9303     FORMAT('DJCACHEPROF thr ',
     &          I3,1X,I12,1X,I10,1X,I10)
        END SUBROUTINE DJCACHE_REPORT
      END MODULE DJCACHE_MOD
C
