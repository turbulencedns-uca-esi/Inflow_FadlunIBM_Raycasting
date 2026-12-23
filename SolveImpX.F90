!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: SolveImpX.F90                                  !
!    CONTAINS: subroutine SolveImpX                       !
!                                                         !
!    PURPOSE: Inverts the implicit equation in the x      !
!     (periodic) direction for component l (1=vx, 2=vy,   !
!     3=vz, 4=dens). Replaces SolveImpVX_X/SolveImpVYZ_X. !
!                                                         !
!     The coefficients are the same for every line, so    !
!     the cyclic elimination is factorised once per call  !
!     (TriPerConstSetup) and lines are swept in blocks.   !
!     Lines that contain IBM points are solved separately !
!     with the masked rows replaced by the identity.      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpX(l,bet)
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      use ibm_mask
      implicit none
      integer, intent(in) :: l
      real(dp), intent(in) :: bet
      integer :: jc,kc,ic,n,jb,je,nl,il
      integer, parameter :: nb=16
      real(dp) :: fn(nb),xn(nb)
      real(dp), dimension(nx) :: p,q,s
      real(dp), dimension(nx) :: amil,acil,apil,fil
      real(dp), allocatable :: sav(:,:)
      real(dp) :: betadx,a,b,c,dninv

      betadx = bet*al*dx1q
      a = -betadx
      b = -betadx
      c = 1.0d0+2.0d0*betadx
      n = nxm

!     Lines with IBM points: solve them first, from the original
!     right-hand side, and keep the result
      nl = count(lmx(1:nym,kstart:kend,l))
      if(nl.gt.0) then
       allocate(sav(1:nxm,nl))
       il = 0
       do kc=kstart,kend
        do jc=1,nym
         if(.not.lmx(jc,kc,l)) cycle
         il = il+1
         do ic=1,nxm
          if(ibmk(ic,jc,kc,l)) then
           amil(ic)=0.0d0
           acil(ic)=1.0d0
           apil(ic)=0.0d0
          else
           amil(ic)=a
           acil(ic)=c
           apil(ic)=b
          end if
          fil(ic)=rhs(ic,jc,kc)
         end do
         call PerTridiagSolve(amil,acil,apil,fil,1,nxm,nx)
         sav(1:nxm,il)=fil(1:nxm)
        end do
       end do
      end if

!     All lines, constant coefficients
      call TriPerConstSetup(n,a,b,c,p,q,s,dninv)

      do kc=kstart,kend
        do jb=1,nym,nb
          je=min(jb+nb-1,nym)
          do jc=jb,je
             fn(jc-jb+1) = rhs(n,jc,kc)
             rhs(1,jc,kc) = rhs(1,jc,kc)*p(1)
          enddo
          do ic=2,n-1
             do jc=jb,je
                rhs(ic,jc,kc) = (rhs(ic,jc,kc)-a*rhs(ic-1,jc,kc))*p(ic)
             enddo
          enddo
          do jc=jb,je
             rhs(n,jc,kc) = 0.d0
          enddo
          do ic=n-1,1,-1
             do jc=jb,je
                rhs(ic,jc,kc) = rhs(ic,jc,kc)+q(ic)*rhs(ic+1,jc,kc)
             enddo
          enddo
          do jc=jb,je
             xn(jc-jb+1) = (fn(jc-jb+1)-b*rhs(1,jc,kc) &
                           -a*rhs(n-1,jc,kc))*dninv
          enddo
          do ic=1,n-1
             do jc=jb,je
                rhs(ic,jc,kc) = xn(jc-jb+1)*s(ic)+rhs(ic,jc,kc)
             enddo
          enddo
          do jc=jb,je
             rhs(n,jc,kc) = xn(jc-jb+1)
          enddo
        end do
      end do

!     Put back the IBM lines
      if(nl.gt.0) then
       il = 0
       do kc=kstart,kend
        do jc=1,nym
         if(.not.lmx(jc,kc,l)) cycle
         il = il+1
         rhs(1:nxm,jc,kc)=sav(1:nxm,il)
        end do
       end do
       deallocate(sav)
      end if

      return
      end subroutine SolveImpX
