!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CheckMaxVel.F90                                !
!    CONTAINS: subroutine CheckMaxVel                     !
!                                                         ! 
!    PURPOSE: Check maximum velocity to assure that it    !
!      is between bounds                                  !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CheckMaxVel
!RO   This routine calculates the maximum velocities 
!     A NaN anywhere sets all three maxima to huge() so that the
!     blowup check in main stops the run (max() ignores NaN).
      use param
      use local_arrays, only: vy,vz,vx
      use mpi_param, only: kstart,kend
      use mpih
      use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
      implicit none
      real(dp)    :: my_vmax2,my_vmax3,my_vmax1,fnan
      integer :: jc,kc,ic

      my_vmax1=-100.d0
      my_vmax2=-100.d0
      my_vmax3=-100.d0
      fnan=0.d0

      do kc=kstart,kend
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(jc,ic) &
!$OMP  REDUCTION(max: my_vmax1,my_vmax2,my_vmax3,fnan)
       do jc=1,nym
        do ic=1,nxm
         my_vmax1 = max(my_vmax1,abs(vx(ic,jc,kc)))
         my_vmax2 = max(my_vmax2,abs(vy(ic,jc,kc)))
         my_vmax3 = max(my_vmax3,abs(vz(ic,jc,kc)))
         if(ieee_is_nan(vx(ic,jc,kc)).or.ieee_is_nan(vy(ic,jc,kc)) &
            .or.ieee_is_nan(vz(ic,jc,kc))) fnan=1.d0
        enddo
       enddo
!$OMP  END PARALLEL DO
      enddo

      vmax(1)=my_vmax1
      vmax(2)=my_vmax2
      vmax(3)=my_vmax3

      call MpiAllMaxRealScalar(vmax(1))
      call MpiAllMaxRealScalar(vmax(2))
      call MpiAllMaxRealScalar(vmax(3))
      call MpiAllMaxRealScalar(fnan)
      if(fnan.gt.0.d0) vmax(1:3)=huge(1.d0)

      return   
      end     
