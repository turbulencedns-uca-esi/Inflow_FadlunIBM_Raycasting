!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CreateInitialConditions.F90                    !
!    CONTAINS: subroutine CreateInitialConditions         !
!                                                         ! 
!    PURPOSE: Initialization routine. Sets initial        !
!     conditions for velocity                             !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CreateInitialConditions
      use param
      use local_arrays, only: vy,vz,vx,dens
      use mpi_param, only: kstart,kend
      use mpih
      implicit none
      integer :: j,k,i
      real :: xxx,yyy,eps
      integer :: kc

      eps=0.01d0
      do k=kstart-1,kend+1
      kc=k
      if(kc.lt.1) then
      kc=1
      elseif(kc.gt.nz) then
      kc=nz
      endif
        do j=1,ny
           do i=1,nx
           vx(i,j,k) = 0.0d0
           vy(i,j,k)=0.0d0
           vz(i,j,k)=0.0d0
         enddo
        enddo
      enddo

      do k=kstart-1,kend+1
      kc=k
      if(kc.lt.1) then
      kc=1
      elseif(kc.gt.nz) then
      kc=nz
      endif
      if((kc.gt.240).and.(kc.lt.280)) then
      do j=1,min(30,nym)   ! scalar blob next to the lower wall (grid-index based)
       do i=1,nx
        dens(i,j,k)=1.0
       end do
      end do
      end if
      end do

      return                                                            
      end                                                               
