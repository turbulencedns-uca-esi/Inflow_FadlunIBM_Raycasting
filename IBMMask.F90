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
      real(dp), allocatable :: tmp(:,:,:), tmpt(:,:,:)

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
      use precision_mod, only: dp
!     Solves am(k)*x(k-1)+ac(k)*x(k)+ap(k)*x(k+1) = f(k), k=1..n
!     (am(1) and ap(n) are ignored), with every row where msk is true
!     replaced by x(k) = f(k). The matrices of the implicit solves are
!     diagonally dominant, so no pivoting is needed. f is overwritten
!     with the solution.
      implicit none
      integer, intent(in) :: n
      real(dp), intent(in) :: am(n),ac(n),ap(n)
      logical, intent(in) :: msk(n)
      real(dp), intent(inout) :: f(n)
      real(dp) :: c(n), b, m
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
!     ray.data holds the whole-domain IBM point lists.
!
!     Format IBMRAY03 (unformatted, sequential):
!       'IBMRAY03'
!       nx, ny, nz, istr, istr3
!       xlen, ylen, zlen, strr, str3
!       stlfx, nbfx, stlsum        (STL name, triangle count, vertex sum)
!       then for each component l=1..4:
!         (inside count, forcing count)
!         forcing points, in blocks:  n ; indgeo(n,3) ; indgeoe(n,3) ; distb(n)
!         inside points, in blocks:   n ; indgeoee(n,3)
!     Each rank writes its slab's points as one block, in rank (= k)
!     order. The older format (no header, one record per integer) is
!     still read, without the checks.

      subroutine WriteRayData
      use mpih
      use param
      use ibm_param
      implicit none
      integer :: l,n,r,totf,toti

      if(myid.eq.0) then
       open(555,file='ray.data',form='unformatted',status='replace')
       write(555) 'IBMRAY03'
       write(555) nx,ny,nz,istr,istr3
       write(555) xlen,ylen,zlen,strr,str3
       write(555) stlfx,nbfx,stlsum
       close(555)
      end if

      do l=1,4
       call MPI_ALLREDUCE(npunfx(l),totf,1,MPI_INTEGER,MPI_SUM, &
                          MPI_COMM_WORLD,ierr)
       call MPI_ALLREDUCE(npunifx(l),toti,1,MPI_INTEGER,MPI_SUM, &
                          MPI_COMM_WORLD,ierr)
       if(myid.eq.0) then
        open(555,file='ray.data',form='unformatted',status='old', &
             position='append')
        write(555) toti,totf
        close(555)
       end if
       call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       do r=0,numtasks-1
        n = npunfx(l)
        if(myid.eq.r.and.n.gt.0) then
         open(555,file='ray.data',form='unformatted',status='old', &
              position='append')
         write(555) n
         write(555) indgeo(l,1:n,1:3)
         write(555) indgeoe(l,1:n,1:3)
         write(555) distb(l,1:n)
         close(555)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       enddo
       do r=0,numtasks-1
        n = npunifx(l)
        if(myid.eq.r.and.n.gt.0) then
         open(555,file='ray.data',form='unformatted',status='old', &
              position='append')
         write(555) n
         write(555) indgeoee(l,1:n,1:3)
         close(555)
        end if
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
       enddo
      enddo

      end subroutine WriteRayData

!==============================================================================
!     Read ray.data, keeping only the points of this rank's slab. The
!     header must match the current grid and domain; if the STL named in
!     input file exists, it must also match the one ray.data was made from.

      subroutine ReadRayData
      use mpih
      use param
      use ibm_param
      use mpi_param, only: kstart,kend
      implicit none
      integer :: l,n,m,totf,toti,a(3),b(3),ios,ngot,nch,j
      integer :: rnx,rny,rnz,ristr,ristr3,rnb
      real(dp) :: d,rxl,ryl,rzl,rstr,rstr3,rsum
      character(len=8) :: tag
      character(len=50) :: rstl
      logical :: ex
      integer, allocatable :: ia(:,:), ib(:,:)
      real(dp), allocatable :: dd(:)

      npunfx = 0
      npunifx = 0
      open(555,file='ray.data',form='unformatted',status='old')
      read(555,iostat=ios) tag
      if(ios.ne.0 .or. tag.ne.'IBMRAY03') then
!      old format: no header, nothing to check
       if(ismaster) write(*,*) 'ray.data is in the old format: it is ', &
          'not checked against the grid or the STL'
       rewind(555)
       do l=1,4
        read(555) toti,totf
        do n=1,totf
         do m=1,3
          read(555) a(m)
          read(555) b(m)
          read(555) d
         enddo
         call keepf(l,a,b,d)
        enddo
        do n=1,toti
         do m=1,3
          read(555) a(m)
         enddo
         call keepi(l,a)
        enddo
       enddo
       close(555)
       return
      end if

      read(555) rnx,rny,rnz,ristr,ristr3
      read(555) rxl,ryl,rzl,rstr,rstr3
      read(555) rstl,rnb,rsum
      if(rnx.ne.nx.or.rny.ne.ny.or.rnz.ne.nz.or.ristr.ne.istr.or. &
         ristr3.ne.istr3.or.rxl.ne.xlen.or.ryl.ne.ylen.or.rzl.ne.zlen &
         .or.rstr.ne.strr.or.rstr3.ne.str3) then
       if(ismaster) then
        write(*,*) 'ray.data was made for another grid or domain:'
        write(*,*) '  ray.data: n =',rnx,rny,rnz,' istr =',ristr,ristr3
        write(*,*) '            L =',rxl,ryl,rzl,' str  =',rstr,rstr3
        write(*,*) '  input   : n =',nx,ny,nz,' istr =',istr,istr3
        write(*,*) '            L =',xlen,ylen,zlen,' str  =',strr,str3
        write(*,*) 'Set IRAY=1 to ray-cast again.'
       end if
       call MpiAbort
      end if
      inquire(file=trim(stlfx),exist=ex)
      if(ex) then
       call ReadSTL(stlfx)
       if(nbfx.ne.rnb.or.abs(stlsum-rsum).gt.1.0d-10*max(1.0d0,abs(rsum))) then
        if(ismaster) then
         write(*,*) 'ray.data was made from a different STL: ', &
                    trim(rstl),' (',rnb,' triangles), but the input names ', &
                    trim(stlfx),' (',nbfx,' triangles)'
         write(*,*) 'Set IRAY=1 to ray-cast again.'
        end if
        call MpiAbort
       end if
      else
       if(ismaster) write(*,*) 'ray.data: STL ',trim(stlfx), &
          ' not found, so it is not checked (made from ',trim(rstl),')'
      end if

      do l=1,4
       read(555) toti,totf
       ngot = 0
       do while(ngot.lt.totf)
        read(555) nch
        allocate(ia(nch,3),ib(nch,3),dd(nch))
        read(555) ia
        read(555) ib
        read(555) dd
        do j=1,nch
         call keepf(l,ia(j,:),ib(j,:),dd(j))
        enddo
        deallocate(ia,ib,dd)
        ngot = ngot+nch
       enddo
       ngot = 0
       do while(ngot.lt.toti)
        read(555) nch
        allocate(ia(nch,3))
        read(555) ia
        do j=1,nch
         call keepi(l,ia(j,:))
        enddo
        deallocate(ia)
        ngot = ngot+nch
       enddo
      enddo
      close(555)

      contains

!     keep a forcing / inside point if it is in this rank's slab
      subroutine keepf(l,a,b,d)
      integer, intent(in) :: l,a(3),b(3)
      real(dp), intent(in) :: d
      if(a(3).ge.kstart.and.a(3).le.kend) then
       npunfx(l) = npunfx(l)+1
       call ibm_reserve(npunfx(l),0)
       indgeo(l,npunfx(l),:) = a
       indgeoe(l,npunfx(l),:) = b
       distb(l,npunfx(l)) = d
      end if
      end subroutine keepf

      subroutine keepi(l,a)
      integer, intent(in) :: l,a(3)
      if(a(3).ge.kstart.and.a(3).le.kend) then
       npunifx(l) = npunifx(l)+1
       call ibm_reserve(0,npunifx(l))
       indgeoee(l,npunifx(l),:) = a
      end if
      end subroutine keepi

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
