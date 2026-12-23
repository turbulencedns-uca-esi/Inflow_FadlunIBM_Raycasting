!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ExplicitTermsVY.F90                            !
!    CONTAINS: subroutine ExplicitTermsVY                 !
!                                                         ! 
!    PURPOSE: Compute the non-linear terms associated to  !
!     the velocity in the y (wall-bounded) dimension      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      subroutine ExplicitTermsVY
      use param
      use local_arrays, only: vy,vz,dph,vx,dens
      use mpi_param, only: kstart,kend
      use outflow_vars
      implicit none
      integer :: kc,kp,jp,jm,jc,ic,im,ip
      integer :: kmm,kpp
      integer :: kstartp, kendp
      real(dp)    :: h22,h23,udx1,h21

      udx1=dx1*0.25d0

      if (kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      end if

      if (kend.eq.nzm) then
       kendp=nzm-1
      else
       kendp=kend
      end if

      do kc=kstart,kend
       kmm=kmv(kc)
       kpp=kpv(kc)
       kp=kc+1
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,im,ip) &
!$OMP  PRIVATE(h21,h22,h23)
       do jc=2,nym
        jm=jc-1
        jp=jc+1
        do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)
 
!     vx vy term

      h21=( (vy(ip,jc,kc)+vy(ic,jc,kc)) &
           *(vx(ip,jc,kc)+vx(ip,jm,kc)) &
           -(vy(ic,jc,kc)+vy(im,jc,kc)) &
           *(vx(ic,jc,kc)+vx(ic,jm,kc)) &
          )*udx1
      
!     vy vy term

      h22=( (vy(ic,jp,kc)+vy(ic,jc,kc)) &
           *(vy(ic,jp,kc)+vy(ic,jc,kc)) &
           -(vy(ic,jm,kc)+vy(ic,jc,kc)) &
           *(vy(ic,jm,kc)+vy(ic,jc,kc)) &
          )*udx2c(jc)*0.25d0

!     buoyancy (Boussinesq): +fconv*dens, dens averaged to the vy face
      dph(ic,jc,kc)=-(h21+h22) &
                    +fconv*0.5d0*(dens(ic,jc,kc)+dens(ic,jm,kc))
       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      do kc=kstartp,kendp
       kmm=kmv(kc)
       kpp=kpv(kc)
       kp=kc+1
       do jc=2,nym
        jm=jmv(jc)
        do ic=1,nxm
         h23=((vz(ic,jc,kp)+vz(ic,jm,kp))*(vy(ic,jc,kpp)+vy(ic,jc,kc)) &
             -(vz(ic,jc,kc)+vz(ic,jm,kc))*(vy(ic,jc,kc)+vy(ic,jc,kmm)) &
             )*udx3m(kc)*0.25d0
 
          dph(ic,jc,kc)= dph(ic,jc,kc) -h23
 
         end do
        end do
       end do

!
!  OUTFLOW
!       
      if(kend.eq.nzm) then
      kc=nzm
      kmm=kc-1
      do jc=2,nym
      do ic=1,nxm
      jm=jmv(jc)
      h23=( qb2n(ic,jc)*(qb3n(ic,jc)+qb3n(ic,jm)) &
         -(vz(ic,jc,kc)+vz(ic,jm,kc))*(vy(ic,jc,kc)+vy(ic,jc,kmm)) &
         *0.5d0 )*udx3m(kc)*0.5d0
      dph(ic,jc,kc)=dph(ic,jc,kc)-h23
      enddo
      enddo
      end if
!
!  INFLOW
!       
      if(kstart.eq.1) then
      kc=1
      kp=kc+1
      do jc=2,nym
      jm=jmv(jc)
      do ic=1,nxm
      h23= &
         ( (vz(ic,jc,kp)+vz(ic,jm,kp))*(vy(ic,jc,kc)+vy(ic,jc,kp))*0.5d0 &
          -qb2s(ic,jc)*(qb3s(ic,jc)+qb3s(ic,jm)))*udx3m(kc)*0.5d0 
      dph(ic,jc,kc)=dph(ic,jc,kc)-h23
      enddo    
      enddo    
      end if
      
      return
      end
