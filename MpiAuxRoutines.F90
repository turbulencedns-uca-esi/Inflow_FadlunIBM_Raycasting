!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: MpiAuxRoutines.F90                             !
!    CONTAINS: subroutines MPI*                           !
!                                                         ! 
!    PURPOSE: Wrappers for MPI Routines                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine MpiBcastInt(n)
      use mpih
      implicit none
      integer, intent(inout) :: n
      
      call MPI_BCAST(n,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastInt

!==============================================================================

      subroutine MpiBcastReal(n)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: n
      
      call MPI_BCAST(n,1,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal
!==============================================================================

      subroutine MpiBcastReal1DArray(var,sx)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx
      real(dp), dimension(1:sx), intent(inout) :: var
      
      call MPI_BCAST(var,sx,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal1DArray
!==============================================================================

      subroutine MpiBcastReal2DArray(var,sx,sy)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx,sy
      real(dp), dimension(1:sx,1:sy), intent(inout) :: var
      
      call MPI_BCAST(var,sx*sy,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal2DArray
!==============================================================================

      subroutine MpiBarrier
      use mpih
      implicit none
      
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBarrier

!==============================================================================

      subroutine MpiSumRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

       var = buf

      return
      end subroutine MpiSumRealScalar
!==============================================================================

      subroutine MpiAllSumRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

       var = buf

      return
      end subroutine MpiAllSumRealScalar
!==============================================================================

      subroutine MpiMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMaxRealScalar
!==============================================================================

      subroutine MpiAllMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllMaxRealScalar
!==============================================================================

      subroutine MpiMinRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MIN,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMinRealScalar
!==============================================================================

      subroutine MpiSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      real(dp), dimension(1:sz) :: buf
      
       call MPI_REDUCE(var,buf,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiSumReal1D
!==============================================================================
      subroutine MpiAllSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      real(dp), dimension(1:sz) :: buf
      
       call MPI_ALLREDUCE(var,buf,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllSumReal1D
!==============================================================================
      subroutine MpiAllSumReal2D(var,sx,sy)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx,sy
      real(dp), intent(inout), dimension(1:sx,1:sy) :: var
      real(dp), dimension(1:sx,1:sy) :: buf
      
       call MPI_ALLREDUCE(var,buf,sx*sy, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllSumReal2D
!==============================================================================

      subroutine MpiAbort
      use mpih
      implicit none
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)

      return
      end subroutine MpiAbort
!==============================================================================

      subroutine InitializeMPI
      use mpih
      use param, only: ismaster
      implicit none
#ifdef _OPENMP
      integer :: provided

!     with OpenMP only the master thread calls MPI (FUNNELED)
      call MPI_INIT_THREAD(MPI_THREAD_FUNNELED,provided,ierr)
      if(provided.lt.MPI_THREAD_FUNNELED) then
       write(*,*) 'MPI does not provide MPI_THREAD_FUNNELED'
       call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
      endif
#else
      call MPI_INIT(ierr)
#endif
      call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,numtasks,ierr)

      if(myid.eq.0) ismaster = .true.

      return
      end subroutine InitializeMPI

!==============================================================================

      subroutine FinalizeMPI
      use mpih
      implicit none
      call MPI_FINALIZE(ierr)

      return
      end subroutine FinalizeMPI
