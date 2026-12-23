!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: UpdateIOBCs.F90                                !
!    CONTAINS: subroutine UpdateIOBCs                     !
!                                                         ! 
!    PURPOSE: Update qb*s, qb*n boundary conditions based !
!        on other routines                                !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine UpdateIOBCs
      use param
      use outflow_vars
      IMPLICIT NONE
      real(dp) :: darea
      integer :: i,j
 
      qout=0.d0
      qinf=0.d0

!RO   Inflow/outflow velocities are updated, and mass imbalance is checked

      do j=1,nym
        darea=g2ym(j)/dx2/dx1
        do i=1,nxm
          qb1s(i,j) = qb1s(i,j)+dqb1s(i,j)
          qb2s(i,j) = qb2s(i,j)+dqb2s(i,j)
          qb3s(i,j) = qb3s(i,j)+dqb3s(i,j)
          qbds(i,j) = qbds(i,j)+dqbds(i,j)
          qb1n(i,j) = qb1n(i,j)+dqb1n(i,j)
          qb2n(i,j) = qb2n(i,j)+dqb2n(i,j)
          qb3n(i,j) = qb3n(i,j)+dqb3n(i,j)
          qbdn(i,j) = qbdn(i,j)+dqbdn(i,j)
          qout=qout+qb3n(i,j)*darea
          qinf=qinf+qb3s(i,j)*darea
        enddo
      enddo


!     age of air (inflow value stays 0)
      if(iage.eq.1) then
       qbas = qbas+dqbas
       qban = qban+dqban
      endif

      return
      end

