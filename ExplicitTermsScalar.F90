!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ExplicitTermsScalar.F90                        !
!    CONTAINS: subroutine ExplicitTermsScalar             !
!                                                         ! 
!    PURPOSE: Compute the non-linear terms associated to  !
!     a scalar (temperature or age of air).               !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsScalar(s,hs,qs,qn,src)
!
!     Advection of a cell-centred scalar s (temperature or age of
!     air) plus a uniform source src: hs = -div(u s) + src.
!     qs, qn: the scalar at the inflow and outflow planes.
!
      use param
      use local_arrays, only: vy,vz,vx
      use mpi_param, only: kstart,kend
      use outflow_vars, only: qb3s,qb3n
      implicit none
      real(dp), intent(in) :: s(1:nx,1:ny,kstart-1:kend+1)
      real(dp), intent(out) :: hs(1:nx,1:ny,kstart:kend)
      real(dp), intent(in) :: qs(nx,ny), qn(nx,ny), src
      integer :: jc,kc
      integer :: kmm,kp,jp,jmm,jpp,ic,imm,ipp
      real(dp)    :: h32,h33,h31
      real(dp)    :: udx1
      integer :: kstartp, kendp


      if(kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      endif

      if (kend.eq.nzm) then
       kendp=nzm-1
      else
       kendp=kend
      end if

      udx1=dx1*0.5d0

      do kc=kstartp,kendp
       kmm=kc-1
       kp=kc+1
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jmm,jpp,jp,ic,imm,ipp) &
!$OMP  PRIVATE(h31,h32,h33)
       do jc=1,nym
        jmm=jmv(jc)
        jpp=jpv(jc)
        jp=jc+1
        do ic=1,nxm
         imm=imv(ic)
         ipp=ipv(ic)


      h31=(vx(ipp,jc,kc)*(s(ipp,jc,kc)+s(ic,jc,kc))- &
           vx(ic,jc,kc)*(s(ic,jc,kc)+s(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(s(ic,jpp,kc)+s(ic,jc,kc))- &
           vy(ic,jc,kc)*(s(ic,jc,kc)+s(ic,jmm,kc)) &
          ) *udx2m(jc)*0.5d0


      h33=(vz(ic,jc,kp)*(s(ic,jc,kp)+s(ic,jc,kc))- &
           vz(ic,jc,kc)*(s(ic,jc,kc)+s(ic,jc,kmm)) &
          )*udx3m(kc)*0.5d0

      hs(ic,jc,kc)=-(h31+h32+h33)+src

       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      if(kend.eq.nzm) then
       kc=nzm
       kmm=kc-1
       do jc=1,nym
        jmm=jmv(jc)
        jpp=jpv(jc)
        jp=jc+1
        do ic=1,nxm
         imm=imv(ic)
         ipp=ipv(ic)
         

      h31=(vx(ipp,jc,kc)*(s(ipp,jc,kc)+s(ic,jc,kc))- &
           vx(ic,jc,kc)*(s(ic,jc,kc)+s(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(s(ic,jpp,kc)+s(ic,jc,kc))- &
           vy(ic,jc,kc)*(s(ic,jc,kc)+s(ic,jmm,kc)) &
          ) *udx2m(jc)*0.5d0

       h33=(qn(ic,jc)*qb3n(ic,jc) &
          -(vz(ic,jc,kc))*(s(ic,jc,kc)+s(ic,jc,kmm)) &
          *0.5d0)*udx3m(kc)

         hs(ic,jc,kc)=-(h31+h32+h33)+src
        enddo
       enddo
      end if
!
! INFLOW
!
      if(kstart.eq.1) then
       kc=1
       kp=kc+1
       do jc=1,nym
        jmm=jmv(jc)
        jpp=jpv(jc)
        jp=jc+1
        do ic=1,nxm
         imm=imv(ic)
         ipp=ipv(ic)
      h31=(vx(ipp,jc,kc)*(s(ipp,jc,kc)+s(ic,jc,kc))- &
           vx(ic,jc,kc)*(s(ic,jc,kc)+s(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(s(ic,jpp,kc)+s(ic,jc,kc))- &
           vy(ic,jc,kc)*(s(ic,jc,kc)+s(ic,jmm,kc)) &
          ) *udx2m(jc)*0.5d0

         h33=-(qs(ic,jc)*qb3s(ic,jc) &
             -vz(ic,jc,kp)*(s(ic,jc,kc)+s(ic,jc,kp)) &
             *0.5d0)*udx3m(kc)

         hs(ic,jc,kc)=-(h31+h32+h33)+src
        enddo
       enddo
      end if

      return
      end
