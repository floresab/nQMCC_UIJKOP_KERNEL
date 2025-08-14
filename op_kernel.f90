MODULE FBN_KINDS
!-----------------------------------------------------------------------
  IMPLICIT NONE
! ----------------------------------------------------------------------
  INTEGER,PARAMETER :: HPI = SELECTED_INT_KIND(4)        ! 2-BYTE INTEGER
  INTEGER,PARAMETER :: SPI = SELECTED_INT_KIND(9)        ! 4-BYTE INTEGER
  INTEGER,PARAMETER :: DPI = SELECTED_INT_KIND(18)       ! 8-BYTE INTEGER
! ----------------------------------------------------------------------
  INTEGER,PARAMETER :: SPF = SELECTED_REAL_KIND(6,37)    ! 4-BYTE REAL (FLOAT)
  INTEGER,PARAMETER :: DPF = SELECTED_REAL_KIND(15,307)  ! 8-BYTE REAL (FLOAT)
! ----------------------------------------------------------------------
#if no_quad == 1
  INTEGER,PARAMETER :: QPI = SELECTED_INT_KIND(9)        !=> 8 BYTE INT
  INTEGER,PARAMETER :: QPF = SELECTED_REAL_KIND(15,307)  !=> 8 BYTE REAL
#else
  INTEGER,PARAMETER :: QPI = SELECTED_INT_KIND(38)       !16-BYTE INTEGER
  INTEGER,PARAMETER :: QPF = SELECTED_REAL_KIND(33,4931) !16-BYTE REAL (FLOAT)
#endif
! ----------------------------------------------------------------------
END MODULE FBN_KINDS
! ----------------------------------------------------------------------
MODULE OPERATOR_CORRELATION_KERNELS
!-----------------------------------------------------------------------
  USE FBN_KINDS, ONLY: SPI,DPF
! ----------------------------------------------------------------------
  IMPLICIT NONE
! ----------------------------------------------------------------------
  TYPE :: UIJK_KERNEL_T
! ----------------------------------------------------------------------
    COMPLEX(dpf),DIMENSION(:),ALLOCATABLE :: CF56,CF23,CF1,CF2,CFB,CFE
    REAL(dpf),   DIMENSION(:),ALLOCATABLE :: XMM,XMMT,XMMP,XMMPT,XTN,XTNT,XEE,XEET
! ----------------------------------------------------------------------
    CONTAINS
! ----------------------------------------------------------------------
      PROCEDURE :: ALLOCATE => ALLOCATE_UIJK_KERNEL
      PROCEDURE :: MAP_TO => MAP_TO_DEVICE_UIJK_KERNEL
      PROCEDURE :: UPDATE => UPDATE_DEVICE_UIJK_KERNEL
! ----------------------------------------------------------------------
  END TYPE UIJK_KERNEL_T
! ----------------------------------------------------------------------
  CONTAINS
! ----------------------------------------------------------------------
    SUBROUTINE ALLOCATE_UIJK_KERNEL(SELF,NPAIRS)
      CLASS (UIJK_KERNEL_T), INTENT(INOUT) :: SELF
      INTEGER(spi),          INTENT(IN)    :: NPAIRS
      ALLOCATE(SELF%CF56(NPAIRS))
      ALLOCATE(SELF%CF23(NPAIRS))
      ALLOCATE(SELF%CF1(NPAIRS))
      ALLOCATE(SELF%CF2(NPAIRS))
      ALLOCATE(SELF%CFB(NPAIRS))
      ALLOCATE(SELF%CFE(NPAIRS))
      ALLOCATE(SELF%XMM(NPAIRS))
      ALLOCATE(SELF%XMMT(NPAIRS))
      ALLOCATE(SELF%XMMP(NPAIRS))
      ALLOCATE(SELF%XMMPT(NPAIRS))
      ALLOCATE(SELF%XTN(NPAIRS))
      ALLOCATE(SELF%XTNT(NPAIRS))
      ALLOCATE(SELF%XEE(NPAIRS))
      ALLOCATE(SELF%XEET(NPAIRS))
    END SUBROUTINE ALLOCATE_UIJK_KERNEL
! ----------------------------------------------------------------------
    SUBROUTINE MAP_TO_DEVICE_UIJK_KERNEL(SELF)
      CLASS (UIJK_KERNEL_T), INTENT(INOUT) :: SELF
      !!$omp target enter data map(to: &
      !!$omp& self%cf56(:),self%cf23(:),self%cf1(:),self%cf2(:),self%cfb(:),self%cfe(:) &
      !!$omp&,self%xmm(:),self%xmmt(:),self%xmmp(:),self%xmmpt(:),self%xtn(:),self%xtnt(:),self%xee(:),self%xeet(:))
    END SUBROUTINE MAP_TO_DEVICE_UIJK_KERNEL
! ----------------------------------------------------------------------
    SUBROUTINE UPDATE_DEVICE_UIJK_KERNEL(SELF)
      CLASS (UIJK_KERNEL_T), INTENT(INOUT) :: SELF
      !!$omp target update data map(to: &
      !!$omp& self%cf56(:),self%cf23(:),self%cf1(:),self%cf2(:),self%cfb(:),self%cfe(:) &
      !!$omp&,self%xmm(:),self%xmmt(:),self%xmmp(:),self%xmmpt(:),self%xtn(:),self%xtnt(:),self%xee(:),self%xeet(:))
    END SUBROUTINE UPDATE_DEVICE_UIJK_KERNEL
! ----------------------------------------------------------------------
    SUBROUTINE UIJKOP_GPU_KERNEL(NS,NT,NSG,NPAIRS,MSS,TDOTT,UIJKF,IORD,CR)
! ----------------------------------------------------------------------
      INTEGER(spi),                        INTENT(IN)    :: NS,NT,NSG,NPAIRS
      INTEGER(spi),DIMENSION(4,NSG,NPAIRS),INTENT(IN)    :: MSS
      REAL(dpf),   DIMENSION(NT,NT,NPAIRS),INTENT(IN)    :: TDOTT
      TYPE(UIJK_KERNEL_T),                 INTENT(IN)    :: UIJKF
      INTEGER(spi),DIMENSION(NPAIRS),      INTENT(IN)    :: IORD
      COMPLEX(dpf),DIMENSION(NS,NT),       INTENT(INOUT) :: CR
! ----------------------------------------------------------------------
      COMPLEX(dpf), DIMENSION(:,:),ALLOCATABLE  :: CL
! ----------------------------------------------------------------------
      INTEGER(spi) :: J,K,KP,IDD,IUU,IDU,IUD,IG,JP
      REAL(dpf)    :: TDT
      COMPLEX(dpf) :: CDD,CUU,CSS,CTT_IDD,CTT_IUD,CTT_IDU,CTT_IUU
! ----------------------------------------------------------------------
      ALLOCATE(CL(NS,NT))
! ----------------------------------------------------------------------
      !!$omp target data map(tofrom: cr) map(alloc: cl(ns,nt)) map(to: ns,nt,nsg,npairs,mss(:,:,:),iord(:),tdott(:,:,:) &
      !!$omp target enter data map(to: uijkf%cf56(:),uijkf%cf23(:),uijkf%cf1(:),uijkf%cf2(:),uijkf%cfb(:),uijkf%cfe(:) &
      !!$omp& ,uijkf%xmm(:),uijkf%xmmt(:),uijkf%xmmp(:),uijkf%xmmpt(:),uijkf%xtn(:),uijkf%xtnt(:),uijkf%xee(:),uijkf%xeet(:))
      !!$omp target teams&
      !!$omp& map(alloc: cl(ns,nt)) &
      !!$omp& map(to: ns,nt,nsg,npairs,iord,mss,tdott) &
      !!$omp& map(tofrom: cr)
! ----------------------------------------------------------------------
      DO K=1,NPAIRS
! ----------------------------------------------------------------------
        KP=IORD(K)
! ----------------------------------------------------------------------
        IF (MOD(K,2).EQ.1) THEN
! ----------------------------------------------------------------------
          !!$omp distribute parallel do &
          !!$omp& default(none) &
          !!$omp& private(jp,idd,iud,idu,iuu,cdd,cuu,css,tdt,ctt_idd,ctt_iud,ctt_idu,ctt_iuu) &
          !!$omp& shared(nt,nsg,kp,mss,tdott,cl,cr,uijkf) &
          !!$omp& collapse(2)
          DO J=1,NT
            DO IG=1,NSG
              IDD=MSS(1,IG,KP)
              IUD=MSS(2,IG,KP)
              IDU=MSS(3,IG,KP)
              IUU=MSS(4,IG,KP)
              CTT_IDD=0._dpf
              CTT_IUD=0._dpf
              CTT_IDU=0._dpf
              CTT_IUU=0._dpf
              DO JP=1,NT !tau . tau
                TDT=TDOTT(J,JP,KP)
                IF(TDT.NE.0._dpf) THEN
                  CTT_IDD=CTT_IDD+TDT*CR(IDD,JP)
                  CTT_IUD=CTT_IUD+TDT*CR(IUD,JP)
                  CTT_IDU=CTT_IDU+TDT*CR(IDU,JP)
                  CTT_IUU=CTT_IUU+TDT*CR(IUU,JP)
                END IF
              END DO
              CDD=UIJKF%XTN(KP)*CR(IDD,J)+UIJKF%XTNT(KP)*CTT_IDD
              CUU=UIJKF%XTN(KP)*CR(IUU,J)+UIJKF%XTNT(KP)*CTT_IUU
              CSS=UIJKF%XTN(KP)*(CR(IDU,J)+CR(IUD,J))+UIJKF%XTNT(KP)*(CTT_IDU+CTT_IUD)
              CL(IDD,J)=UIJKF%XEE(KP)*CR(IDD,J)+UIJKF%XEET(KP)*CTT_IDD &
         &             +UIJKF%CF56(KP)*CUU-UIJKF%CF23(KP)*CSS &
         &             +UIJKF%CF1(KP)*CTT_IUD &
         &             +UIJKF%CF2(KP)*CTT_IDU &
         &             +UIJKF%CFB(KP)*CTT_IUU
              CL(IUU,J)=UIJKF%XEE(KP)*CR(IUU,J)+UIJKF%XEET(KP)*CTT_IUU &
         &             +CONJG(UIJKF%CF56(KP))*CDD+CONJG(UIJKF%CF23(KP))*CSS &
         &             -CONJG(UIJKF%CF1(KP))*CTT_IDU &
         &             -CONJG(UIJKF%CF2(KP))*CTT_IUD &
         &             +CONJG(UIJKF%CFB(KP))*CTT_IDD
              CL(IUD,J)=UIJKF%XMM(KP)*CR(IUD,J)+UIJKF%XMMT(KP)*CTT_IUD &
         &             +UIJKF%XMMP(KP)*CR(IDU,J)+(UIJKF%XMMPT(KP)+UIJKF%CFE(KP))*CTT_IDU &
         &             +(UIJKF%CF23(KP)*CUU-CONJG(UIJKF%CF23(KP))*CDD) &
         &             +CONJG(UIJKF%CF1(KP))*CTT_IDD &
         &             -UIJKF%CF2(KP)*CTT_IUU
              CL(IDU,J)=UIJKF%XMM(KP)*CR(IDU,J)+UIJKF%XMMT(KP)*CTT_IDU &
         &             +UIJKF%XMMP(KP)*CR(IUD,J)+(UIJKF%XMMPT(KP)+CONJG(UIJKF%CFE(KP)))*CTT_IUD &
         &             +(UIJKF%CF23(KP)*CUU-CONJG(UIJKF%CF23(KP))*CDD) &
         &             -UIJKF%CF1(KP)*CTT_IUU &
         &             +CONJG(UIJKF%CF2(KP))*CTT_IDD
            END DO
          END DO
! ----------------------------------------------------------------------
        ELSE !ODD K
! ----------------------------------------------------------------------
          !!$omp distribute parallel do &
          !!$omp& default(none) &
          !!$omp& private(jp,idd,iud,idu,iuu,cdd,cuu,css,tdt,ctt_idd,ctt_iud,ctt_idu,ctt_iuu) &
          !!$omp& shared(nt,nsg,kp,mss,tdott,cl,cr,uijkf) &
          !!$omp& collapse(2)
          DO J=1,NT
            DO IG=1,NSG
              IDD=MSS(1,IG,KP)
              IUD=MSS(2,IG,KP)
              IDU=MSS(3,IG,KP)
              IUU=MSS(4,IG,KP)
              CTT_IDD=0._dpf
              CTT_IUD=0._dpf
              CTT_IDU=0._dpf
              CTT_IUU=0._dpf
              DO JP=1,NT !tau . tau
                TDT=TDOTT(J,JP,KP)
                IF(TDT.NE.0._dpf) THEN
                  CTT_IDD=CTT_IDD+TDT*CL(IDD,JP)
                  CTT_IUD=CTT_IUD+TDT*CL(IUD,JP)
                  CTT_IDU=CTT_IDU+TDT*CL(IDU,JP)
                  CTT_IUU=CTT_IUU+TDT*CL(IUU,JP)
                END IF
              END DO
              CDD=UIJKF%XTN(KP)*CL(IDD,J)+UIJKF%XTNT(KP)*CTT_IDD
              CUU=UIJKF%XTN(KP)*CL(IUU,J)+UIJKF%XTNT(KP)*CTT_IUU
              CSS=UIJKF%XTN(KP)*(CL(IDU,J)+CL(IUD,J))+UIJKF%XTNT(KP)*(CTT_IDU+CTT_IUD)
              CR(IDD,J)=UIJKF%XEE(KP)*CL(IDD,J)+UIJKF%XEET(KP)*CTT_IDD &
         &             +UIJKF%CF56(KP)*CUU-UIJKF%CF23(KP)*CSS &
         &             +UIJKF%CF1(KP)*CTT_IUD &
         &             +UIJKF%CF2(KP)*CTT_IDU &
         &             +UIJKF%CFB(KP)*CTT_IUU
              CR(IUU,J)=UIJKF%XEE(KP)*CL(IUU,J)+UIJKF%XEET(KP)*CTT_IUU &
         &             +CONJG(UIJKF%CF56(KP))*CDD+CONJG(UIJKF%CF23(KP))*CSS &
         &             -CONJG(UIJKF%CF1(KP))*CTT_IDU &
         &             -CONJG(UIJKF%CF2(KP))*CTT_IUD &
         &             +CONJG(UIJKF%CFB(KP))*CTT_IDD
              CR(IUD,J)=UIJKF%XMM(KP)*CL(IUD,J)+UIJKF%XMMT(KP)*CTT_IUD &
         &             +UIJKF%XMMP(KP)*CL(IDU,J)+(UIJKF%XMMPT(KP)+UIJKF%CFE(KP))*CTT_IDU &
         &             +(UIJKF%CF23(KP)*CUU-CONJG(UIJKF%CF23(KP))*CDD) &
         &             +CONJG(UIJKF%CF1(KP))*CTT_IDD &
         &             -UIJKF%CF2(KP)*CTT_IUU
              CR(IDU,J)=UIJKF%XMM(KP)*CL(IDU,J)+UIJKF%XMMT(KP)*CTT_IDU &
         &             +UIJKF%XMMP(KP)*CL(IUD,J)+(UIJKF%XMMPT(KP)+CONJG(UIJKF%CFE(KP)))*CTT_IUD &
         &             +(UIJKF%CF23(KP)*CUU-CONJG(UIJKF%CF23(KP))*CDD) &
         &             -UIJKF%CF1(KP)*CTT_IUU &
         &             +CONJG(UIJKF%CF2(KP))*CTT_IDD
            END DO
          END DO
! ----------------------------------------------------------------------
        END IF
! ----------------------------------------------------------------------
      END DO
! ----------------------------------------------------------------------
      IF (MOD(NPAIRS,2).EQ.1) CR=CL
! ----------------------------------------------------------------------
      !!$omp end target teams
! ----------------------------------------------------------------------
    END SUBROUTINE UIJKOP_GPU_KERNEL
! ----------------------------------------------------------------------
END MODULE OPERATOR_CORRELATION_KERNELS
! ----------------------------------------------------------------------
PROGRAM MAIN
  USE FBN_KINDS
  USE OPERATOR_CORRELATION_KERNELS
  IMPLICIT NONE
  TYPE(UIJK_KERNEL_T) :: UIJKF

  INTEGER(spi),PARAMETER :: NS=4096 !carbon-12
  INTEGER(spi),PARAMETER :: NT=132
  INTEGER(spi),PARAMETER :: NSG=1024
  INTEGER(spi),PARAMETER :: NPAIRS=66
  INTEGER(spi),PARAMETER :: LOOPS=100
  INTEGER(spi), DIMENSION(:,:,:), ALLOCATABLE  :: MSS
  REAL(dpf), DIMENSION(:,:,:),    ALLOCATABLE  :: TDOTT
  INTEGER(spi), DIMENSION(:), ALLOCATABLE  :: iorder
  COMPLEX(dpf), DIMENSION(:,:),    ALLOCATABLE  :: PSI,PSI_CORRECT
  real(dpf) :: error
  INTEGER(spi) :: K,N,funit,i,j
  ALLOCATE(MSS(4,NSG,NPAIRS),SOURCE=0_spi)
  ALLOCATE(TDOTT(NT,NT,NPAIRS),SOURCE=0._dpf)
  ALLOCATE(IORDER(NPAIRS),SOURCE=0_spi)
  ALLOCATE(PSI(NS,NT),SOURCE=CMPLX(0._dpf,0._dpf,KIND=dpf))
  ALLOCATE(PSI_CORRECT(NS,NT),SOURCE=CMPLX(0._dpf,0._dpf,KIND=dpf))
  CALL UIJKF%ALLOCATE(NPAIRS)
  OPEN(NEWUNIT=funit,FILE="c12.dat",FORM='UNFORMATTED',ACTION="READ")
  read(funit) MSS
  read(funit) TDOTT
  read(funit) UIJKF%CF56 
  read(funit) UIJKF%CF23 
  read(funit) UIJKF%CF1  
  read(funit) UIJKF%CF2  
  read(funit) UIJKF%CFB  
  read(funit) UIJKF%CFE  
  read(funit) UIJKF%XMM  
  read(funit) UIJKF%XMMT 
  read(funit) UIJKF%XMMP 
  read(funit) UIJKF%XMMPT
  read(funit) UIJKF%XTN  
  read(funit) UIJKF%XTNT 
  read(funit) UIJKF%XEE  
  read(funit) UIJKF%XEET 
  read(funit) IORDER
  read(funit) PSI
  read(funit) PSI_CORRECT
  close(funit)
  call UIJKOP_GPU_KERNEL(NS,NT,NSG,NPAIRS,MSS,TDOTT,UIJKF,IORDER,psi)
  error=0._dpf
  do j=1,nt
  do i=1,ns
    error = error+abs(psi(i,j)-psi_correct(i,j))
  end do
  end do
  print *, "error: ",error
END PROGRAM MAIN
