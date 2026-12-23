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
      real(dp) :: xxx,yyy,eps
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
!     scalar blob next to the lower wall at the outflow end, in physical
!     coordinates: z >= 0.97677*zlen and y <= 0.1171875*ylen. On the
!     grid of the repository's input.nml (256^3, istr3=6, str3=16) this is
!     exactly the original index range k>=241, j<=30.
      if(zm(min(kc,nzm)).ge.0.97677d0*zlen) then
      do j=1,nym
       if(ym(j).le.0.1171875d0*ylen) then
        do i=1,nx
         dens(i,j,k)=1.0d0
        end do
       end if
      end do
      end if
      end do

      return                                                            
      end                                                               
