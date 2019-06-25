!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CorrectVelocity.F90                            !
!    CONTAINS: subroutine CorrectVelocity                 !
!                                                         ! 
!    PURPOSE: Update velocities with the pressure         !
!     correction to enforce incompresibility              !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CorrectVelocity
      use param
      use local_arrays, only: vy,vz,dph,vx
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,jm,kc,km,ic,im
      integer :: kstartp
      real    :: usukm,usujm,udx1,locdph

      if (kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      end if

      udx1 = al*dt*dx1
      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,jm,ic,im,locdph)
        do jc=1,n2m
          jm=jmv(jc)
          usujm = al*dt*udx2c(jc)
          do ic=1,n1m
          im=imv(ic)
          locdph=dph(ic,jc,kc)
          vx(ic,jc,kc)=vx(ic,jc,kc)-(locdph-dph(im,jc,kc))*udx1
          vy(ic,jc,kc)=vy(ic,jc,kc)-(locdph-dph(ic,jm,kc))*usujm
        enddo 
       enddo
!$OMP  END PARALLEL DO
      enddo

!RO   Apply BCs

      vx(n1,:,:) = vx(1,:,:)
      vy(:,1,:) =0.0d0
      vy(:,n2,:) =0.0d0

!RO   Correct Q3

      do kc=kstartp,kend
       km=kc-1
       usukm = al*dt*udx3c(kc)
       do jc=1,n2m
        do ic=1,n1m
         vz(ic,jc,kc)=vz(ic,jc,kc)-(dph(ic,jc,kc)-dph(ic,jc,km))*usukm
         end do
        end do
       end do

      return
      end
