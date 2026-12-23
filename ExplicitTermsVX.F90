!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ExplicitTermsVX.F90                            !
!    CONTAINS: subroutine ExplicitTermsVX                 !
!                                                         ! 
!    PURPOSE: Compute the non-linear terms associated to  !
!     the velocity in the x (periodic) dimension          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsVX
      use param
      use local_arrays, only: vy,vz,vx,dq
      use mpi_param, only: kstart,kend
      use outflow_vars
      implicit none
      integer :: kc,kp,jp,jm,jc,ic,im,ip
      integer :: kmm,kpp
      integer :: kstartp, kendp
      real(dp)    :: h11,h12,h13,udx1

 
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
!$OMP  PRIVATE(h11,h12,h13)
       do jc=1,nym
        jm=jmv(jc)
        jp=jpv(jc)
        do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)
      
!     vx vx term
!
!
!      d  v_x v_x 
!      ------------
!      d   x      
!
      h11=( (vx(ip,jc,kc)+vx(ic,jc,kc)) &
           *(vx(ip,jc,kc)+vx(ic,jc,kc)) &
           -(vx(im,jc,kc)+vx(ic,jc,kc)) &
           *(vx(im,jc,kc)+vx(ic,jc,kc)) &
          )*udx1

!     vx vy term
!
!     d  v_x v_y 
!     ------------
!     d   y      
!
        h12=( (vy(ic,jc+1,kc)+vy(im,jc+1,kc)) &
             *(vx(ic,jp,kc)+vx(ic,jc,kc)) &
             -(vy(ic,jc,kc)+vy(im,jc,kc)) &
             *(vx(ic,jc,kc)+vx(ic,jm,kc)) &
            )*udx2m(jc)*0.25d0
  
        dq(ic,jc,kc)=-(h11+h12)
 
        enddo
       enddo
!$OMP  END PARALLEL DO
      enddo

!RO   Separate out non-linear x-z term due to Inflow/Outflow

      do kc=kstartp,kendp
       kmm=kmv(kc)
       kpp=kpv(kc)
       kp=kc+1
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,jm,jp,ic,im,ip) &
!$OMP  PRIVATE(h11,h12,h13)
       do jc=1,nym
        jm=jmv(jc)
        jp=jpv(jc)
        do ic=1,nxm
         im=imv(ic)
         ip=ipv(ic)
      
!
!     vx vz term
!
!     d  v_x v_z 
!     -----------
!     d   z      
!
      h13=((vz(ic,jc,kp)+vz(im,jc,kp))*(vx(ic,jc,kpp)+vx(ic,jc,kc)) &
          -(vz(ic,jc,kc)+vz(im,jc,kc))*(vx(ic,jc,kc)+vx(ic,jc,kmm)) &
          )*udx3m(kc)*0.25d0
 
      dq(ic,jc,kc)=-h13+dq(ic,jc,kc)
 
        enddo
       enddo
!$OMP  END PARALLEL DO
      enddo

!
! OUTFLOW Boundary Conditions
!

      if(kend.eq.nzm) then
       kc=nzm
       kmm=kc-1
       do jc=1,nym
        do ic=1,nxm
         im=imv(ic)
         h13=(qb1n(ic,jc)*(qb3n(ic,jc)+qb3n(im,jc))  &
          -(vz(ic,jc,kc)+vz(im,jc,kc))*(vx(ic,jc,kc)+vx(ic,jc,kmm)) &
          *0.5d0)*udx3m(kc)*0.5d0
         dq(ic,jc,kc)=dq(ic,jc,kc)-h13
        enddo
       enddo
      end if
!
! INFLOW Boundary Conditions
!
      if(kstart.eq.1) then
       kc=1
       kp=kc+1
       do jc=1,nym
        do ic=1,nxm
         im=imv(ic)
         h13=-(qb1s(ic,jc)*(qb3s(ic,jc)+qb3s(im,jc))  &
             -(vz(ic,jc,kp)+vz(im,jc,kp))*(vx(ic,jc,kc)+vx(ic,jc,kp)) &
             *0.5d0)*udx3m(kc)      *0.5d0
         dq(ic,jc,kc)=dq(ic,jc,kc)-h13
        enddo
       enddo
      end if

      return
      end
