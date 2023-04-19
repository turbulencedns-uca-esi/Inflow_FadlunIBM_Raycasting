!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ExplicitTermsTemp.F90                          !
!    CONTAINS: subroutine ExplicitTermsTemp               !
!                                                         ! 
!    PURPOSE: Compute the non-linear terms associated to  !
!     the temperature.                                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsTemp
      use param
      use local_arrays, only: vy,vz,hro,vx,dens
      use mpi_param, only: kstart,kend
      use outflow_vars, only: qbdn, qbds,qb3s,qb3n
      implicit none
      integer :: jc,kc
      integer :: kmm,kp,jp,jmm,jpp,ic,imm,ipp
      real    :: h32,h33,h31
      real    :: udx1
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

      udx1=dx1*0.25

      do kc=kstartp,kendp
       kmm=kc-1
       kp=kc+1
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,jmm,jpp,jp,im,ip)
!$OMP& PRIVATE(h31,h32,h33)
       do jc=1,nym
        jmm=jmv(jc)
        jpp=jpv(jc)
        jp=jc+1
        do ic=1,nxm
         imm=imv(ic)
         ipp=ipv(ic)


      h31=(vx(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))- &
           vx(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(dens(ic,jpp,kc)+dens(ic,jc,kc))- &
           vy(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jmm,kc)) &
          ) *udx2m(jc)*0.25


      h33=(vz(ic,jc,kp)*(dens(ic,jc,kp)+dens(ic,jc,kc))- &
           vz(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jc,kmm)) &
          )*udx3c(kc)*0.25

      hro(ic,jc,kc)=-(h31+h32+h33)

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
         

      h31=(vx(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))- &
           vx(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(dens(ic,jpp,kc)+dens(ic,jc,kc))- &
           vy(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jmm,kc)) &
          ) *udx2m(jc)*0.25

       h33=(qbdn(ic,jc)*qb3n(ic,jc) &
          -(vz(ic,jc,kc))*(dens(ic,jc,kc)+dens(ic,jc,kmm)) &
          *0.5)*udx3m(kc)*0.5

         hro(ic,jc,kc)=-(h31+h32+h33)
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
      h31=(vx(ipp,jc,kc)*(dens(ipp,jc,kc)+dens(ic,jc,kc))- &
           vx(ic,jc,kc)*(dens(ic,jc,kc)+dens(imm,jc,kc)) &
          )*udx1

      h32=(vy(ic,jp,kc)*(dens(ic,jpp,kc)+dens(ic,jc,kc))- &
           vy(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jmm,kc)) &
          ) *udx2m(jc)*0.25

         h33=-(qbds(ic,jc)*qb3s(ic,jc) &
             -vz(ic,jc,kc)*(dens(ic,jc,kc)+dens(ic,jc,kp)) &
             *0.5)*udx3m(kc)      *0.5

         hro(ic,jc,kc)=-(h31+h32+h33)
        enddo
       enddo
      end if

      return
      end
