!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: QuitRoutine.F90                                !
!    CONTAINS: subroutine QuitRoutine, NotifyError        !
!                                                         ! 
!    PURPOSE: Routines to exit the program and write the  !
!     data if necessary                                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine QuitRoutine(tin,normalexit,errorcode)
      use hdf5
      use mpih
      use param
      implicit none
      logical, intent(in) :: normalexit
      integer :: errorcode
      real(dp) :: tin(3)

      if(errorcode.ne.100) then !EP skip if already finalized

      tin(3) = MPI_WTIME()
      if(ismaster) write(6,'(a,f10.2,a)') 'Total Iteration Time = ',tin(3) -tin(2),' sec.'

!     divergence failure: every rank reports where (collective)
      if(errorcode.eq.169) call LocateLargeDivergence

      if(ismaster) then
       call NotifyError(errorcode)
      endif

      if(normalexit) then
       call mpi_write_continua
       call WriteStats
!     the inflow plane lives on rank 0, the outflow plane and its
!     radiative BC history on the last rank
      if(ismaster) call write_inflow_vars
      if(myid.eq.numtasks-1) call write_outflow_vars
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)
      else
       call MpiAbort
      endif

      call dfftw_destroy_plan(fwd_plan)
      call dfftw_destroy_plan(bck_plan)

      call HdfClose

      if(ismaster) then
        open(27,file="Total_time.out")
        write(27,*)"Total simulation time in sec.: ", tin(3)-tin(1)
        close(27)
      endif
 

      if(ismaster) call CloseLogs

      call mem_dealloc
      call FinalizeMPI

      endif

      end subroutine QuitRoutine

!====================================================================================

      subroutine NotifyError(errorcode)
      use param
      implicit none
      integer, intent(in) :: errorcode

      if(errorcode.eq.166) then
        write(6,168) dt
168     format(10x,'dt too small, DT= ',e14.7)
      else if(errorcode.eq.165) then
        write(6,164)
164     format(10x,'cfl too large  ')
      else if(errorcode.eq.266) then
        write(6,268)
268     format(10x,'velocities diverged (|u|>1000 or NaN)')
      else if(errorcode.eq.169) then
        write(6,178)
        write(6,179)
        write(6,180)
178     format(10x,'divergence above resid after the pressure correction')
179     format(10x,'(see the per-rank report above). Check dt/CFL,')
180     format(10x,'the IBM geometry and the inflow/outflow settings')
      else if(errorcode.eq.333) then
         write(*,*) "time greater than tmax"
         write(*,*) "statistics and continuation updated"
      else if(errorcode.eq.334) then
         write(*,*) "walltime greater than walltimemax"
         write(*,*) "statistics and continuation updated"
      else if(errorcode.eq.444) then
         write(*,*) "FFT size in nx is not efficient"
      else
         write(*,*) "Maximum number of timesteps reached"
      end if

      return
      end

