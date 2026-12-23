!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolvePressureDCT.F90                           !
!    CONTAINS: subroutine SolvePressureDCT                !
!                                                         !
!    PURPOSE: Pressure correction for a uniform y grid    !
!     (istr=0). The Poisson equation is diagonalised by   !
!     an FFT in x (periodic) and a DCT-II in y (Neumann   !
!     walls on the staggered grid), both done in the z    !
!     slabs, where x-y planes are local. After the        !
!     transpose to x pencils, every (x-mode, y-mode) pair !
!     is a tridiagonal system in z (stretched grid,       !
!     Neumann at inflow and outflow), solved by the       !
!     Thomas algorithm across all x-modes at once.        !
!     The mean mode (kx=0, ky=0) is singular and pinned.  !
!                                                         !
!     Cost: O(N log N) per step, against O(nx*ny*nz^2)    !
!     for the eigendecomposition solve used for stretched !
!     y grids (SolvePressureCorrection).                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolvePressureDCT
      use param
      use local_arrays, only: dph
      use mpi_param, only: istart,iend,kstart,kend
      implicit none
      integer :: i,j,k
      real(dp), allocatable, dimension(:,:,:), save :: dpht
      real(dp), allocatable, dimension(:,:), save :: cp
      real(dp), allocatable, dimension(:), save :: akx
      real(dp)    :: xr(nxm)
      complex(dp) :: xa(nxmh)
      real(dp)    :: fnorm, b, m, dg

      if(.not.allocated(dpht)) then
       allocate(dpht(istart:iend,1:ny,1:nz))
       allocate(cp(istart:iend,1:nzm))
       allocate(akx(istart:iend))
       dpht = 0.0d0
       do i=istart,iend
        akx(i) = ak1(imhv(i))
       end do
      end if

!     forward FFT (x) and DCT-II (y) in every z slab
!     (the 1/nxm and 1/(2*nym) normalisations are applied in the solve)
      do k=kstart,kend
       do j=1,nym
        do i=1,nxm
         xr(i)=dph(i,j,k)
        end do
        call dfftw_execute_dft_r2c(fwd_plan,xr,xa)
        do i=1,nxmh
         dctbuf(i,j)=real(xa(i),dp)
         dctbuf(i+nxmh,j)=aimag(xa(i))
        end do
       end do
       call dfftw_execute_r2r(dct_fwd,dctbuf,dctbuf)
       do j=1,nym
        do i=1,nx+1
         dph(i,j,k)=dctbuf(i,j)
        end do
       end do
      end do

      call PackZ_UnpackX(nx,ny,nz, &
             dph(1:nx+1,1:ny,kstart:kend), &
             dpht(istart:iend,1:ny,1:nz))

!     tridiagonal solves in z, all x-modes of one y-mode together:
!     amphk*p(k-1) + (acphk - akx - ak2)*p(k) + apphk*p(k+1) = f(k)
      fnorm = 1.0d0/(real(nxm,dp)*2.0d0*real(nym,dp))

      do j=1,nym
       k=1
       do i=istart,iend
        if(j.eq.1.and.imhv(i).eq.1) then
!        mean mode (kx=0, ky=0): the z system is singular (Neumann
!        at both ends); pin p(1)=0 by replacing its first row
         cp(i,k) = 0.0d0
         dpht(i,j,k) = 0.0d0
        else
         dg = acphk(k)-akx(i)-ak2(j)
         cp(i,k) = apphk(k)/dg
         dpht(i,j,k) = dpht(i,j,k)*fnorm/dg
        end if
       end do
       do k=2,nzm
        m = amphk(k)
        do i=istart,iend
         dg = acphk(k)-akx(i)-ak2(j)
         b = 1.0d0/(dg-m*cp(i,k-1))
         cp(i,k) = apphk(k)*b
         dpht(i,j,k) = (dpht(i,j,k)*fnorm-m*dpht(i,j,k-1))*b
        end do
       end do
       do k=nzm-1,1,-1
        do i=istart,iend
         dpht(i,j,k) = dpht(i,j,k)-cp(i,k)*dpht(i,j,k+1)
        end do
       end do
      end do

      call PackX_UnpackZ(nx,ny,nz, &
             dpht(istart:iend,1:ny,1:nz), &
             dph(1:nx+1,1:ny,kstart:kend))

!     inverse DCT (DCT-III, y) and inverse FFT (x)
      do k=kstart,kend
       do j=1,nym
        do i=1,nx+1
         dctbuf(i,j)=dph(i,j,k)
        end do
       end do
       call dfftw_execute_r2r(dct_bck,dctbuf,dctbuf)
       do j=1,nym
        do i=1,nxmh
         xa(i)=cmplx(dctbuf(i,j),dctbuf(i+nxmh,j),dp)
        end do
        call dfftw_execute_dft_c2r(bck_plan,xa,xr)
        do i=1,nxm
         dph(i,j,k)=xr(i)
        end do
       end do
      end do

      return
      end subroutine SolvePressureDCT
