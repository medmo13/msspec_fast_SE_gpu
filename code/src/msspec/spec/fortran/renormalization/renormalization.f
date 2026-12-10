      SUBROUTINE COEF_RENORM(NDIF)
C
C  This subroutine computes the coefficients for the renormalization
C     of the multiple scattering series. These coefficients are
C     expressed as C_REN(K) where K is the multiple scattering order.
C     REN2 is the value of the mixing (or renormalization) parameter.
C
C     NDIF is the scattering order at which the series is truncated,
C     so that K varies from 0 to NDIF.
C
C  COMMON /RENORM/:
C
C     I_REN = 1 : renormalization in terms of G_n matrices (n : N_REN)
C           = 2 : renormalization in terms of the Sigma_n matrices
C           = 3 : renormalization in terms of the Z_n matrices
C           = 4 : renormalization in terms of the Pi_1 matrix
C
C     N_REN = n
C
C     REN   = REN_R+IC*REN_I : omega
C
C                                        Last modified :  5 Dec 2026
C
      USE DIM_MOD
      USE C_RENORM_MOD
      USE RENORM_MOD
      IMPLICIT NONE
C
      INTEGER NDIF
      REAL*8 C(0:NDIF_M,0:NDIF_M)
C
      COMPLEX*16 REN,REN2,COEF1,ZEROC,ONEC,IC,SUM_K,T1,T2
      COMPLEX*16 POW_OM,POW_1M
      INTEGER J,K,N,M,IN,NS,E1,E2
C
      ZEROC=(0.D0,0.D0)
      ONEC=(1.D0,0.D0)
      IC=(0.D0,1.D0)
C
      REN=DCMPLX(DBLE(REN_R),DBLE(REN_I))
C
C  Initialisation of renormalization coefficients
C
      DO J=0,NDIF
        C_REN(J)=(0.,0.)
      ENDDO
      IF(I_REN.LE.0) RETURN
C
C  Computing the binomial coefficients C(N,K) = N! / (K! (N-K)!)
C
      C=0.D0
      C(0,0)=1.D0
      IF(NDIF.GE.1) THEN
        C(1,0)=1.D0
        C(1,1)=1.D0
      ENDIF
      DO N=2,NDIF
        C(N,0)=1.D0
        C(N,N)=1.D0
        DO K=1,N-1
          C(N,K)=C(N-1,K)+C(N-1,K-1)
        ENDDO
      ENDDO
C
      IF(I_REN.LE.3) THEN
C
C  Computing the modified renormalization parameter REN2 (g_n,s_n,zeta)
C
        IF(I_REN.EQ.1) THEN
C.....(g_n,G_n) renormalization
          REN2=REN**N_REN
        ELSEIF(I_REN.EQ.2) THEN
C.....(s_n,Sigma_n) renormalization
          IF(ABS(ONEC-REN).LT.1.D-12) THEN
            REN2=ONEC
          ELSE
            REN2=(ONEC-REN**(N_REN+1))/(DBLE(N_REN+1)*(ONEC-REN))
          ENDIF
        ELSEIF(I_REN.EQ.3) THEN
C.....(zeta_n,Z_n) renormalization
          REN2=-(ONEC-REN)**(N_REN+1)
        ENDIF
C
        COEF1=ONEC-REN2
        DO K=0,NDIF
          SUM_K=ONEC
          DO J=K+1,NDIF
            SUM_K=SUM_K+DCMPLX(C(J,K),0.D0)*(COEF1**(J-K))
          ENDDO
          C_REN(K)=CMPLX(SUM_K*(REN2**(K+1)))
        ENDDO
C
      ELSEIF(I_REN.EQ.4) THEN
C
C  Loewdin (Pi_1) renormalization (Takatsu et al. PCCP 2022, Eqs. 35-37)
C  Truncated at Pi_1^NS with NS=(NDIF-1)/2 (exact up to K^(2*NS+1))
C
        COEF1=ONEC-REN
        NS=0
        IF(NDIF.GE.2) NS=(NDIF-1)/2
        DO K=0,NDIF
          IN=K/2
          SUM_K=ZEROC
          DO M=IN,MIN(K,NS)
            IF(K-M.EQ.0) THEN
              POW_OM=ONEC
            ELSE
              POW_OM=REN**(K-M)
            ENDIF
            T1=ZEROC
            IF((2*M.GE.K).AND.(K-M.LE.M)) THEN
              E1=2*M-K
              IF(E1.EQ.0) THEN
                POW_1M=ONEC
              ELSE
                POW_1M=COEF1**E1
              ENDIF
              T1=DCMPLX(C(M,K-M),0.D0)*POW_OM*POW_1M
            ENDIF
            T2=ZEROC
            IF((K-M-1.GE.0).AND.(K-M-1.LE.M).AND.(2*M+1.GE.K)) THEN
              E2=2*M-K+1
              IF(E2.EQ.0) THEN
                POW_1M=ONEC
              ELSE
                POW_1M=COEF1**E2
              ENDIF
              T2=DCMPLX(C(M,K-M-1),0.D0)*POW_OM*POW_1M
            ENDIF
            SUM_K=SUM_K+T1+T2
          ENDDO
          C_REN(K)=CMPLX(SUM_K)
        ENDDO
C
      ENDIF
C
      END
C
C=======================================================================
C
      SUBROUTINE COEF_LOEWDIN(NDIF)
C
C  This subroutine computes the coefficients for the Loewdin expansion
C     of the multiple scattering series. These coefficients are
C     expressed as C_LOW(K) where K is the multiple scattering order.
C     REN is the value of the mixing (or renormalization) parameter.
C     NDIF is the scattering order at which the series is truncated,
C     so that K varies from 0 to NDIF.
C
C  Corresponds to parameter I_REN = 5
C
C                                        Last modified :  5 Dec 2026
C
      USE DIM_MOD
      USE C_RENORM_MOD, C_LOW => C_REN
      USE RENORM_MOD
      IMPLICIT NONE
C
      INTEGER NDIF,J,N,K
      COMPLEX*16 X(0:NDIF_M,0:NDIF_M),SUM_L,POWER
      COMPLEX*16 REN,ZEROC,ONEC,IC
C
      ZEROC=(0.D0,0.D0)
      ONEC=(1.D0,0.D0)
      IC=(0.D0,1.D0)
C
      REN=DCMPLX(DBLE(REN_R),DBLE(REN_I))
C
      DO J=0,NDIF
        C_LOW(J)=(0.,0.)
      ENDDO
C
      POWER=ONEC/REN
      DO N=0,NDIF
        POWER=POWER*REN
        IF(N.EQ.0) THEN
          X(N,0)=ONEC
        ELSE
          X(N,0)=ZEROC
        ENDIF
        DO K=1,NDIF
          IF(K.GT.N) THEN
            X(N,K)=ZEROC
          ELSEIF(K.EQ.N) THEN
            X(N,K)=POWER*X(N-1,K-1)
          ELSE
            X(N,K)=X(N-1,K)*(REN-POWER)+POWER*X(N-1,K-1)
          ENDIF
        ENDDO
      ENDDO
C
      DO N=0,NDIF
        SUM_L=ZEROC
        DO K=N,NDIF
          SUM_L=SUM_L+X(K,N)
        ENDDO
        C_LOW(N)=CMPLX(SUM_L)
      ENDDO
C
      END

