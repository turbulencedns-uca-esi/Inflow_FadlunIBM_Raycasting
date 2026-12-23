
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CorrectPressure.F90                            !
!    CONTAINS: subroutine CorrectPressure                 !
!                                                         ! 
!    PURPOSE: Apply the pressure correction to the        !
!     pressure                                            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CorrectPressure
      use param
      use local_arrays, only: pr,dph
      use mpi_param, only: kstart,kend
      implicit none
      integer :: kp,km,jm,jp,jc,kc,ic,ip,im
      real(dp)    :: be,amm,acc,app
      real(dp)    :: ammj,accj,appj

!    the pressure is evaluated at the center of the box.
!     p^{n+1} = p^{n} + phi^{n+1} - b * Nabla^2 phi^{n+1}
!
      be=al*beta
      do kc=kstart,kend
        kp=kpv(kc)
        km=kmv(kc)
        amm=amphk(kc)
        acc=acphk(kc)
        app=apphk(kc)
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,im,ip,ammj,accj,appj)
        do jc=1,nym
          jm=jmv(jc)
          jp=jpv(jc)
          ammj=amphj(jc)
          accj=acphj(jc)
          appj=apphj(jc)
          do ic=1,nxm
            im=imv(ic)
            ip=ipv(ic)
            pr(ic,jc,kc)=pr(ic,jc,kc)+dph(ic,jc,kc)-be*( &
             (dph(ip,jc,kc)-2.0d0*dph(ic,jc,kc)+dph(im,jc,kc))*dx1q+ &
             (dph(ic,jp,kc)*appj+dph(ic,jc,kc)*accj+dph(ic,jm,kc)*ammj)+ &
             (dph(ic,jc,kp)*app+dph(ic,jc,kc)*acc+dph(ic,jc,km)*amm))
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo
      return
      end
