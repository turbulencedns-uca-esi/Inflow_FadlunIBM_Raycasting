!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: TimeMarcher.F90                                !
!    CONTAINS: subroutine TimeMarcher                     !
!                                                         ! 
!    PURPOSE: Main time integrating routine, which calls  !
!     other subroutines for calculating the Navier-Stokes !
!     equations and advancing velocity in time            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine TimeMarcher
      use param
      use local_arrays
      use mpih
      use outflow_vars
      use mpi_param, only: kstart,kend
      implicit none
      integer :: ns
      integer :: ic,jc,kc
      real(dp) :: cksum, cksum2, cksum3

      beta=dt/ren*0.5d0
      betasc=dt/pec*0.5d0
      
      do ns=1,nsst                                                 
        al=alm(ns)
        ga=gam(ns)
        ro=rom(ns)


        call CalcIOFlow   

        call ExplicitTermsVX
        call ExplicitTermsVY
        call ExplicitTermsVZ
        call ExplicitTermsScalar(dens,hro,qbds,qbdn,0.0d0)
        if(iage.eq.1) call ExplicitTermsScalar(dage,hag,qbas,qban,1.0d0)

        call ImplicitAndUpdateVX
        call update_lower_ghost(nx,ny,vx)

        call ImplicitAndUpdateVY
        call ImplicitAndUpdateVZ

        call update_upper_ghost(nx,ny,vz)
        
        call CalcLocalDivergence
        call SolvePressureCorrection

        call update_both_ghosts(nx+1,ny,dph,kstart,kend)
        
        call CorrectVelocity 
        call CorrectPressure 

        call update_both_ghosts(nx,ny,vx,kstart,kend)
        call update_both_ghosts(nx,ny,vy,kstart,kend)
        call update_both_ghosts(nx,ny,vz,kstart,kend)
        call update_lower_ghost(nx,ny,pr)
 
        call ImplicitAndUpdateScalar(dens,hro,ruro,qbds,qbdn,dqbds,dqbdn, &
                                     .false.,temb)
        call update_both_ghosts(nx,ny,dens,kstart,kend)

!       age of air: zero normal gradient on the IBM body
        if(iage.eq.1) then
         call ImplicitAndUpdateScalar(dage,hag,ruag,qbas,qban,dqbas, &
                                      dqban,.true.,0.0d0)
         call update_both_ghosts(nx,ny,dage,kstart,kend)
        endif

        call UpdateIOBCs 

        enddo

        if((mod(time,tout).lt.dt).and.ismaster) then
         write(6,*) ' ---------------------------------------- '
         write(6,*) ' T = ',time,' NTIME = ',ntime,' DT = ',dt
        endif

      return                                                            
      end                                                               
