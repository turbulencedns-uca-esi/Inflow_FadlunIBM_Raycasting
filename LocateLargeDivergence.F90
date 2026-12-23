!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: LocateLargeDivergence.F90                      !
!    CONTAINS: subroutine LocateLargeDivergence           !
!                                                         ! 
!    PURPOSE: Debugging routine. Called by all ranks when !
!     the divergence check fails: each rank prints how    !
!     many cells exceed resid and where its largest       !
!     divergence is.                                      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine LocateLargeDivergence
      use param
      use local_arrays, only: vx,vy,vz
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,kp,jp,ic,ip,r,nbad,imax,jmax,kmax
      real(dp)    :: dqcap,dmax

      nbad = 0
      dmax = -1.0d0
      imax = 0; jmax = 0; kmax = 0
      do kc=kstart,kend
        kp=kc+1
        do jc=1,nym
          jp=jpv(jc)
          do ic=1,nxm
            ip=ipv(ic)
            dqcap= (vx(ip,jc,kc)-vx(ic,jc,kc))*dx1 &
                  +(vy(ic,jp,kc)-vy(ic,jc,kc))*dx2 &
                  +(vz(ic,jc,kp)-vz(ic,jc,kc))*udx3m(kc)
            if (abs(dqcap).gt.resid) nbad = nbad+1
            if (abs(dqcap).gt.dmax .or. dqcap.ne.dqcap) then
              dmax = abs(dqcap)
              imax = ic; jmax = jc; kmax = kc
            endif
          enddo
        enddo
      enddo

      if(myid.eq.0) write(*,*) 'rank, cells with |div|>resid, ', &
                               'max |div| at (i,j,k)'
      do r=0,numtasks-1
        if(myid.eq.r) write(*,'(i6,i10,es14.5,a,3i6,a)') myid,nbad,dmax, &
                                 '  (',imax,jmax,kmax,')'
        call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      enddo

      return     
      end
