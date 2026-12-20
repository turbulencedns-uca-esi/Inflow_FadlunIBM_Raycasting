!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: IBMMask.F90                                    !
!    CONTAINS: subroutines SetupIBMMask, TriMaskSolve     !
!                                                         !
!    PURPOSE: Support for imposing the IBM values exactly !
!     in the factored implicit solves. SetupIBMMask marks !
!     the forcing and inside points of every component    !
!     (in the slab and in the transposed z layout) and    !
!     flags the grid lines that contain them; those lines !
!     are solved with the masked rows replaced by the     !
!     identity.                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SetupIBMMask
      use param
      use ibm_param
      use ibm_mask
      use mpi_param, only: kstart,kend,jstart,jend
      implicit none
      integer :: l,n,i,j,k
      real, allocatable :: tmp(:,:,:), tmpt(:,:,:)

      if(allocated(ibmk)) return

      allocate(ibmk(1:nx,1:ny,kstart:kend,4))
      allocate(ibmkt(1:nz,1:nx,jstart:jend,4))
      allocate(lmx(1:ny,kstart:kend,4))
      allocate(lmy(1:nx,kstart:kend,4))
      allocate(lmz(1:nx,jstart:jend,4))
      allocate(tmp(1:nx,1:ny,kstart:kend))
      allocate(tmpt(1:nz,1:nx,jstart:jend))

      ibmk = .false.
      do l=1,4
       do n=1,npunfx(l)
        i=indgeo(l,n,1)
        j=indgeo(l,n,2)
        k=indgeo(l,n,3)
        ibmk(i,j,k,l) = .true.
       end do
!      the scalar has no forcing at its inside points (see
!      ImplicitAndUpdateTemp), so they are not masked
       if(l.eq.4) cycle
       do n=1,npunifx(l)
        i=indgeoee(l,n,1)
        j=indgeoee(l,n,2)
        k=indgeoee(l,n,3)
        ibmk(i,j,k,l) = .true.
       end do
!      the periodic copy i=nx is not solved
       ibmk(nx,:,:,l) = .false.
      end do

      do l=1,4
       tmp = 0.0d0
       where(ibmk(:,:,:,l)) tmp = 1.0d0
       tmpt = 0.0d0
       call PackZ_UnpackR(tmp(:,:,kstart:kend),tmpt(:,:,jstart:jend))
       ibmkt(:,:,:,l) = tmpt.gt.0.5d0
       ibmkt(nz,:,:,l) = .false.

       do k=kstart,kend
        do j=1,ny
         lmx(j,k,l) = any(ibmk(1:nxm,j,k,l))
        end do
        do i=1,nx
         lmy(i,k,l) = any(ibmk(i,1:ny,k,l))
        end do
       end do
       do j=jstart,jend
        do i=1,nx
         lmz(i,j,l) = any(ibmkt(1:nzm,i,j,l))
        end do
       end do
      end do

      deallocate(tmp,tmpt)

      return
      end subroutine SetupIBMMask

!=========================================================


      subroutine TriMaskSolve(n,am,ac,ap,msk,f)
!     Solves am(k)*x(k-1)+ac(k)*x(k)+ap(k)*x(k+1) = f(k), k=1..n
!     (am(1) and ap(n) are ignored), with every row where msk is true
!     replaced by x(k) = f(k). The matrices of the implicit solves are
!     diagonally dominant, so no pivoting is needed. f is overwritten
!     with the solution.
      implicit none
      integer, intent(in) :: n
      real, intent(in) :: am(n),ac(n),ap(n)
      logical, intent(in) :: msk(n)
      real, intent(inout) :: f(n)
      real :: c(n), b, m
      integer :: k

      if(msk(1)) then
       c(1) = 0.0d0
      else
       c(1) = ap(1)/ac(1)
       f(1) = f(1)/ac(1)
      end if
      do k=2,n
       if(msk(k)) then
        c(k) = 0.0d0
       else
        m = am(k)
        b = 1.0d0/(ac(k)-m*c(k-1))
        c(k) = ap(k)*b
        f(k) = (f(k)-m*f(k-1))*b
       end if
      end do
      do k=n-1,1,-1
       f(k) = f(k)-c(k)*f(k+1)
      end do

      return
      end subroutine TriMaskSolve
