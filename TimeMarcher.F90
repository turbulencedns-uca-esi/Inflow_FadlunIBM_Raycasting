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

      beta=dt/ren*0.5d0
      
      do ns=1,nsst                                                 
        al=alm(ns)
        ga=gam(ns)
        ro=rom(ns)

        if(ntime.le.1) then
         aldto = alm(1)*dt
        else
         aldto = al*dt
        end if

        call CalcIOFlow   

        call ExplicitTermsVX
        call ExplicitTermsVY
        call ExplicitTermsVZ
        call ExplicitTermsTemp

        call ImplicitAndUpdateVX
        call update_lower_ghost(n1,n2,vx)

        call ImplicitAndUpdateVY
        call ImplicitAndUpdateVZ

        call update_upper_ghost(n1,n2,vz)
        
        call CalcLocalDivergence
        call SolvePressureCorrection

        call update_both_ghosts(n1+1,n2,dph,kstart,kend)
        
        call CorrectVelocity 
        call CorrectPressure 

        call update_both_ghosts(n1,n2,vx,kstart,kend)
        call update_both_ghosts(n1,n2,vy,kstart,kend)
        call update_both_ghosts(n1,n2,vz,kstart,kend)
        call update_lower_ghost(n1,n2,pr)
 
        call ImplicitAndUpdateTemp
        call update_both_ghosts(n1,n2,dens,kstart,kend)

        call UpdateIOBCs 

        enddo

        if((mod(time,tout).lt.dt).and.ismaster) then
         write(6,*) ' ---------------------------------------- '
         write(6,*) ' T = ',time,' NTIME = ',ntime,' DT = ',dt
        endif

      return                                                            
      end                                                               
