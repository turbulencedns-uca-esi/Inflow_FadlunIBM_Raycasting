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
      elseif(kc.gt.n3) then
      kc=n3
      endif
        do j=1,n2
           do i=1,n1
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
      elseif(kc.gt.n3) then
      kc=n3
      endif
      if((kc.gt.240).and.(kc.lt.280)) then
      do j=1,30
       do i=1,n1
        dens(i,j,k)=1.0
       end do
      end do
      end if
      end do

      return                                                            
      end                                                               
