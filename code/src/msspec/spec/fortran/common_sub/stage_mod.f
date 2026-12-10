C
C=======================================================================
C
C  STAGE_MOD : staged-path capture for future batched (GPU) processing.
C
C  Design (validated incrementally):
C  - Phase A (THIS FILE, behavior-neutral): every completed path that reaches
C    PATHOP is ALSO appended to staged arrays (traversal is serial, no locks).
C    PATHOP still runs inline, so physics is bit-identical; staging only
C    copies. Overflow sets ST_FULL and stops capturing (physics unaffected).
C    Counts let us verify staged == completed-path totals.
C  - Phase B (follow-up): a batched consumer replays staged descriptors
C    (MATDIF recompute ~11% is acceptable waste) through a CUDA kernel,
C    replacing inline PATHOP. Needs per-depth Euler intermediates staged too.
C
      MODULE STAGE_MOD
        USE DIM_MOD
        IMPLICIT NONE
        INTEGER STAGE_CAP
        PARAMETER (STAGE_CAP=1000000)
        INTEGER ST_NPATH
        INTEGER ST_FULL
        INTEGER ST_NDM
        INTEGER ST_CHUNK
        INTEGER ST_BASE
        INTEGER ST_NTOTAL
!$omp threadprivate(ST_NPATH,ST_BASE)
        INTEGER, ALLOCATABLE :: ST_ND(:)
        INTEGER, ALLOCATABLE :: ST_JE(:)
        INTEGER, ALLOCATABLE :: ST_IJ(:)
        INTEGER, ALLOCATABLE :: ST_JPOS(:,:)
        COMPLEX, ALLOCATABLE :: ST_RHO01(:), ST_RHOIJ(:)
        REAL, ALLOCATABLE :: ST_PHI01(:), ST_THIJ(:), ST_PHIIJ(:)
        REAL, ALLOCATABLE :: ST_FREF(:), ST_DIJ(:)
        REAL, ALLOCATABLE :: ST_TH(:,:), ST_PHI(:,:)
        COMPLEX, ALLOCATABLE :: ST_RHO(:,:)
        REAL, ALLOCATABLE :: ST_DW(:,:)
C  Per-depth traversal stacks (threadprivate): bond angle/RHO per depth,
C  written during descent, consumed by STAGE_PUSH. Kept here (not in
C  OMP_SE_MOD) so common_sub stays independent of phd_se-local modules.
        REAL, ALLOCATABLE :: TH_D(:), PHI_D(:)
        COMPLEX, ALLOCATABLE :: RHO_D(:)
!$omp threadprivate(TH_D,PHI_D,RHO_D)
      CONTAINS
        SUBROUTINE STAGE_INIT()
          IF (ALLOCATED(ST_ND)) RETURN
          ST_NDM = NDIF_M
          ALLOCATE(ST_ND(STAGE_CAP))
          ALLOCATE(ST_JE(STAGE_CAP))
          ALLOCATE(ST_IJ(STAGE_CAP))
          ALLOCATE(ST_JPOS(STAGE_CAP,3*ST_NDM))
          ALLOCATE(ST_RHO01(STAGE_CAP))
          ALLOCATE(ST_PHI01(STAGE_CAP))
          ALLOCATE(ST_RHOIJ(STAGE_CAP))
          ALLOCATE(ST_THIJ(STAGE_CAP))
          ALLOCATE(ST_PHIIJ(STAGE_CAP))
          ALLOCATE(ST_FREF(STAGE_CAP))
          ALLOCATE(ST_DIJ(STAGE_CAP))
          ALLOCATE(ST_TH(STAGE_CAP,ST_NDM))
          ALLOCATE(ST_PHI(STAGE_CAP,ST_NDM))
          ALLOCATE(ST_RHO(STAGE_CAP,ST_NDM))
          ALLOCATE(ST_DW(STAGE_CAP,0:ST_NDM))
          ST_NPATH = 0
          ST_FULL = 0
        END SUBROUTINE STAGE_INIT
        SUBROUTINE STAGE_RESET()
          ST_NPATH = 0
          ST_FULL = 0
          ST_NTOTAL = 0
        END SUBROUTINE STAGE_RESET
        SUBROUTINE STAGE_THREAD_INIT()
          USE DIM_MOD
          IF (.NOT.ALLOCATED(TH_D)) THEN
            ALLOCATE(TH_D(0:NDIF_M))
            ALLOCATE(PHI_D(0:NDIF_M))
            ALLOCATE(RHO_D(0:NDIF_M))
          ENDIF
        END SUBROUTINE STAGE_THREAD_INIT
        SUBROUTINE STAGE_PUSH(JPOS,ND,JE,RHO01,PHI01,RHOIJ,THIJ,PHIIJ,
     &FREF,IJ,DIJ)
          USE VARIA_MOD, ONLY: DW
          INTEGER JPOS(NDIF_M,3)
          INTEGER ND, JE, IJ
          COMPLEX RHO01, RHOIJ
          REAL PHI01, THIJ, PHIIJ, FREF, DIJ
          INTEGER K, D, C
          IF (.NOT.ALLOCATED(ST_ND)) CALL STAGE_INIT()
C  Lock-free append: per-thread slots [ST_BASE+1, ST_BASE+ST_CHUNK].
C  ST_BASE/ST_NPATH are threadprivate (set per thread at region entry);
C  slots are disjoint across threads, so no atomics or criticals here.
          IF (ST_NPATH.GE.ST_CHUNK) THEN
            ST_FULL = 1
            RETURN
          ENDIF
          ST_NPATH = ST_NPATH + 1
          K = ST_BASE + ST_NPATH
          ST_ND(K) = ND
          ST_JE(K) = JE
          ST_IJ(K) = IJ
          DO C = 1, 3
            DO D = 1, ND
              ST_JPOS(K,(C-1)*ST_NDM+D) = JPOS(D,C)
            ENDDO
          ENDDO
          ST_RHO01(K) = RHO01
          ST_PHI01(K) = PHI01
          ST_RHOIJ(K) = RHOIJ
          ST_THIJ(K) = THIJ
          ST_PHIIJ(K) = PHIIJ
          ST_FREF(K) = FREF
          ST_DIJ(K) = DIJ
          DO D = 1, ND
            ST_TH(K,D) = TH_D(D)
            ST_PHI(K,D) = PHI_D(D)
            ST_RHO(K,D) = RHO_D(D)
          ENDDO
          DO D = 0, ND-1
            ST_DW(K,D) = DW(D)
          ENDDO
        END SUBROUTINE STAGE_PUSH
      END MODULE STAGE_MOD
C
