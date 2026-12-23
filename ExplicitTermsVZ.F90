!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ExplicitTermsVZ.F90                            !
!    CONTAINS: subroutine ExplicitTermsVZ                 !
!                                                         ! 
!    PURPOSE: Compute the non-linear terms associated to  !
!     the velocity in the z (inflow-outflow) dimension    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ExplicitTermsVZ
      use param
      use local_arrays, only: vy,vz,qcap,vx
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc
      integer :: kmm,km,kp,jp,jmm,jpp,ic,imm,ipp
      real(dp)    :: h32,h33,h31
      real(dp)    :: udx1
      integer :: kstartp, kendp


      if(kstart.eq.1) then
       kstartp=2
      else
       kstartp=kstart
      endif

      if (kend.eq.nzm) then
       kendp=nzm   ! face nzm is advanced too; vz(:,:,nz) holds the outflow value
      else
       kendp=kend
      end if

      udx1=dx1*0.25d0

      do kc=kstartp,kendp
       kmm=kc-1
       km=kmv(kc)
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
!
!
!    vz vx term
!
!
!                d  v_z v_x 
!             -----------
!                d   x      
!
!
      h31=((vx(ipp,jc,kc)+vx(ipp,jc,km)) &
              *(vz(ipp,jc,kc)+vz(ic,jc,kc)) &
              -(vx(ic,jc,kc)+vx(ic,jc,km)) &
              *(vz(ic,jc,kc)+vz(imm,jc,kc)))*udx1

!
!    vz vy term
!
      h32=(((vy(ic,jp,kc)+vy(ic,jp,km)) &
           *(vz(ic,jpp,kc)+vz(ic,jc,kc))) &
          -((vy(ic,jc,kc)+vy(ic,jc,km)) &
           *(vz(ic,jc,kc)+vz(ic,jmm,kc))))*udx2m(jc)*0.25d0


!    vz vz term

      h33=((vz(ic,jc,kp)+vz(ic,jc,kc))*(vz(ic,jc,kp)+vz(ic,jc,kc)) &
          -(vz(ic,jc,kc)+vz(ic,jc,kmm))*(vz(ic,jc,kc)+vz(ic,jc,kmm)) &
          )*udx3c(kc)*0.25d0

      qcap(ic,jc,kc)=-(h31+h32+h33)

       enddo
      enddo
!$OMP  END PARALLEL DO
      enddo

      return
      end
