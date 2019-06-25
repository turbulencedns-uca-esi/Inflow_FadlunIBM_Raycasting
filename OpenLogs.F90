
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: OpenLogs.F90                                   !
!    CONTAINS: subroutine OpenLogs, CloseLogs             !
!                                                         ! 
!    PURPOSE: (1) Initialization routine. Open all log    !
!     files and reset if necessary. (2) Finalization      !
!     routine. Close all log files                        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine OpenLogs
      use param
      implicit none

!EP    nusse.out  in vmaxv.F
      open(95,file='nusse.out',status='unknown',access='sequential', &
     position='append')

!EP   nusse2.out  in densmc.F
      open(97,file="nusse2.out",status='unknown',access='sequential', &
      position='append')

!EP  rms_vel.out in stst.F
      open(94,file='rms_vel.out',status='unknown',position='append', &
      access='sequential')

      if(ireset.eq.1) then    
      rewind(92)
      rewind(94)
      rewind(95)
      rewind(97)
      endif

      return
      end   
      


      subroutine CloseLogs
      implicit none
      close(95)
      close(97)
      close(94)
      return 
      end
