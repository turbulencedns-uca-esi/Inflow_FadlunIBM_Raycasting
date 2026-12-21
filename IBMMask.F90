!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: IBMMask.F90                                    !
!    CONTAINS: SetupIBMMask, TriMaskSolve, WriteRayData,  !
!     ReadRayData, ReportIBMCounts                        !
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

!==============================================================================
!     ray.data holds the whole-domain IBM point lists, per component
!     l=1..4: a record (inside count, forcing count), then for each
!     forcing point and m=1..3 the records indgeo, indgeoe, distb, then
!     for each inside point and m=1..3 the record indgeoee.
!     Each rank holds only its slab's points, in k order, so the ranks
!     append their parts in turn and the file is the same as one written
!     from a whole-domain list.

      subroutine WriteRayData
      use mpih
      use ibm_param
      implicit none
      integer :: l,n,m,r,totf,toti

      do l=1,4
       call MPI_ALLREDUCE(npunfx(l),totf,1,MPI_INTEGER,MPI_SUM, &
                          MPI_COMM_WORLD,ierr)
       call MPI_ALLREDUCE(npunifx(l),toti,1,MPI_INTEGER,MPI_SUM, &
                          MPI_COMM_WORLD,ierr)
       if(myid.eq.0) then
        if(l.eq.1) then
         open(555,file='ray.data',form='unformatted',status='replace')
        else
         open(555,file='ray.data',form='unformatted',status='old', &
              position='append')
        end if
        write(555) toti,totf
        close(555)
       end if
       call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       do r=0,numtasks-1
        if(myid.eq.r.and.npunfx(l).gt.0) then
         open(555,file='ray.data',form='unformatted',status='old', &
              position='append')
         do n=1,npunfx(l)
          do m=1,3
           write(555) indgeo(l,n,m)
           write(555) indgeoe(l,n,m)
           write(555) distb(l,n)
          enddo
         enddo
         close(555)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       enddo
       do r=0,numtasks-1
        if(myid.eq.r.and.npunifx(l).gt.0) then
         open(555,file='ray.data',form='unformatted',status='old', &
              position='append')
         do n=1,npunifx(l)
          do m=1,3
           write(555) indgeoee(l,n,m)
          enddo
         enddo
         close(555)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       enddo
      enddo

      end subroutine WriteRayData

!==============================================================================
!     Read ray.data, keeping only the points of this rank's slab

      subroutine ReadRayData
      use mpih
      use ibm_param
      use mpi_param, only: kstart,kend
      implicit none
      integer :: l,n,m,totf,toti,a(3),b(3)
      real :: d

      npunfx = 0
      npunifx = 0
      open(555,file='ray.data',form='unformatted',status='old')
      do l=1,4
       read(555) toti,totf
       do n=1,totf
        do m=1,3
         read(555) a(m)
         read(555) b(m)
         read(555) d
        enddo
        if(a(3).ge.kstart.and.a(3).le.kend) then
         npunfx(l) = npunfx(l)+1
         call ibm_reserve(npunfx(l),0)
         indgeo(l,npunfx(l),:) = a
         indgeoe(l,npunfx(l),:) = b
         distb(l,npunfx(l)) = d
        end if
       enddo
       do n=1,toti
        do m=1,3
         read(555) a(m)
        enddo
        if(a(3).ge.kstart.and.a(3).le.kend) then
         npunifx(l) = npunifx(l)+1
         call ibm_reserve(0,npunifx(l))
         indgeoee(l,npunifx(l),:) = a
        end if
       enddo
      enddo
      close(555)

      end subroutine ReadRayData

!==============================================================================
!     Print the whole-domain point counts and the largest per-rank list

      subroutine ReportIBMCounts
      use mpih
      use param, only: ismaster
      use ibm_param
      implicit none
      integer :: totf(4),toti(4),mxf,mxi

      call MPI_ALLREDUCE(npunfx,totf,4,MPI_INTEGER,MPI_SUM, &
                         MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(npunifx,toti,4,MPI_INTEGER,MPI_SUM, &
                         MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(maxval(npunfx),mxf,1,MPI_INTEGER,MPI_MAX, &
                         MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(maxval(npunifx),mxi,1,MPI_INTEGER,MPI_MAX, &
                         MPI_COMM_WORLD,ierr)
      if(ismaster) then
       write(6,'(a,4i10)') ' IBM forcing points (vx,vy,vz,dens):',totf
       write(6,'(a,4i10)') ' IBM inside points  (vx,vy,vz,dens):',toti
       write(6,'(a,2i10)') ' largest per-rank list (forcing,inside):', &
                           mxf,mxi
      end if

      end subroutine ReportIBMCounts
