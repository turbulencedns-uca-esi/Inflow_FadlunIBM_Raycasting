!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolvePressureCorrection.F90                    !
!    CONTAINS: subroutine SolvePressureCorrection         !
!                                                         ! 
!    PURPOSE: Compute the pressure correction by solving  !
!     a Poisson equation. Tensorial product method used   !
!     due to grid non-uniformity.                         !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolvePressureCorrection
      use param
      use local_arrays, only: dph
      use mpi_param, only: istart,iend,kstart,kend
      use lapack_blas
      use AuxiliaryRoutines
      IMPLICIT NONE
      integer i,j,k,kp
      integer imh,kz0
      real(dp) :: check_sum
      real(dp) :: alf1, bet1
      real(dp), dimension(nym) :: apph,amph
      real(dp), dimension(ny,nz):: hmn, yfisl
      real(dp), dimension(nz,ny):: hmnt,vmn
      real(dp) :: amphT(nym-1),apphT(nym-1),acphT(nym),appph(nym-2),fphj(nym)
      real(dp) :: acphT_b
      real(dp),allocatable,dimension(:,:,:) :: dpht
      integer info,phpiv(nym)
      real(dp) ::     xr(nxm)
      complex(dp) ::  xa(nxmh)
      real(dp) :: mck2

!     uniform y grid: FFT/DCT/tridiagonal solver
      if(usedct) then
       call SolvePressureDCT
       return
      end if

!     z eigenvalue of the constant mode (wr is ~1e-15, not exactly 0):
!     with kx=0 it gives a singular y system, which is pinned below
      kz0 = minloc(abs(wr(1:nzm)),1)

      call AllocateReal3DArray(dpht,istart,iend,1,ny,1,nz)

      dpht=0.d0

      alf1 = 1.0d0
      bet1 = 0.0d0

      do k=kstart,kend
       do j=1,nym
        do i=1,nxm
         xr(i)=dph(i,j,k)
        end do

        call dfftw_execute_dft_r2c(fwd_plan,xr,xa)

        do i=1,nxmh
         dph(i,j,k)=real(xa(i)/nxm,dp)
        end do

        do i=1,nxmh
         dph(i+nxmh,j,k)=aimag(xa(i)/nxm)
        end do
       end do
      end do



       call PackZ_UnpackX(nx,ny,nz, &
             dph(1:nx+1,1:ny,kstart:kend), &
             dpht(istart:iend,1:ny,1:nz))


      do i=istart,iend
!     do i=1,nx+1

       imh=imhv(i)

       do j=1,nym
        do k=1,nzm
         yfisl(j,k)=dpht(i,j,k)
        end do
       end do

!****************************************************************
       call DGEMM('n','t',nym,nzm,nzm,alf1,yfisl,ny,zmmt,nz,bet1,hmn,ny)

       do k = 1, nzm
        do j = 1, nym
         acphT_b=1.0d0/( acphj(j)-ak1(imh) + wr(k))
         acphT(j) = 1.0d0
         apph(j)= apphj(j)*acphT_b
         amph(j)= amphj(j)*acphT_b
         fphj(j) = hmn(j,k)*acphT_b
        end do

        if(imh.eq.1.and.k.eq.kz0) then
!        mean mode: pin phi(1)=0 instead of factorising a singular
!        Neumann system
         acphT(1) = 1.0d0
         apph(1) = 0.0d0
         fphj(1) = 0.0d0
        end if

        amphT=amph(2:nym)
        apphT=apph(1:(nym-1))

        call dgttrf(nym, amphT, acphT, apphT, appph, phpiv, info)
        call dgttrs('N', nym, 1, amphT, acphT, apphT, appph, phpiv, &
                     fphj, nym, info)

        do j = 1,nym
          vmn(k,j) = fphj(j)
        end do
       end do

       call DGEMM('n','n',nzm,nym,nzm,alf1,zmm,nz,vmn,nz,bet1,hmnt,nz)

!****************************************************************

        do j=1,nym
         do k=1,nzm
           dpht(i,j,k)=hmnt(k,j)
         end do
        end do

       end do

!********** Transpose back to original***************************

       call PackX_UnpackZ(nx,ny,nz, &
             dpht(istart:iend,1:ny,1:nz), &
             dph(1:nx+1,1:ny,kstart:kend))



!================================================================
!   inverse fft applied to the x1 direction
!   from wave number space to physical space

      do k=kstart,kend
       do j=1,nym
        do i=1,nxmh
         xa(i)=cmplx(dph(i,j,k),dph(i+nxmh,j,k),dp)
        end do
      

        call dfftw_execute_dft_c2r(bck_plan,xa,xr)

        do i=1,nxm
         dph(i,j,k)=xr(i)
        end do
       end do
      end do


      call DestroyReal3DArray(dpht)

      return
      end
