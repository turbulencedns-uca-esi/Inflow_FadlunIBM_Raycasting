!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: OutflowIO.F90                                  !
!    CONTAINS: subroutine read_inflow_vars,               !
!      read_outflow_vars,write_inflow_vars,               !
!      write_outflow_vars                                 !
!                                                         ! 
!    PURPOSE: I/O routine for specific files associated   !
!     to inflow-outflow variables                         !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


subroutine read_inflow_vars
      use param
      use outflow_vars
      IMPLICIT NONE
      character*30 :: dsetname,filnam


      filnam = trim('continua_inflow.h5')
      dsetname = trim('qb1s')
      call HdfSerialReadReal2D(dsetname,filnam,qb1s,nx,ny)  
      dsetname = trim('qb2s')
      call HdfSerialReadReal2D(dsetname,filnam,qb2s,nx,ny)  
      dsetname = trim('qb3s')
      call HdfSerialReadReal2D(dsetname,filnam,qb3s,nx,ny)  
      dsetname = trim('qbds')
      call HdfSerialReadReal2D(dsetname,filnam,qbds,nx,ny)  
     


      end subroutine read_inflow_vars

!================================================================================

      subroutine read_outflow_vars
      use param
      use outflow_vars
      use local_arrays, only: vz, dage
      IMPLICIT NONE
      logical, external :: HdfDsetExists
      character*30 :: dsetname,filnam

      filnam = trim('continua_outflow.h5')
      dsetname = trim('qb1n')
      call HdfSerialReadReal2D(dsetname,filnam,qb1n,nx,ny)  
      dsetname = trim('qb2n')
      call HdfSerialReadReal2D(dsetname,filnam,qb2n,nx,ny)  
      dsetname = trim('qb3n')
      call HdfSerialReadReal2D(dsetname,filnam,qb3n,nx,ny)  
      dsetname = trim('qbdn')
      call HdfSerialReadReal2D(dsetname,filnam,qbdn,nx,ny)  
      dsetname = trim('dvxx2o')
      call HdfSerialReadReal2D(dsetname,filnam,dvxx2o,nx,ny)  
      dsetname = trim('dvyx2o')
      call HdfSerialReadReal2D(dsetname,filnam,dvyx2o,nx,ny)  
      dsetname = trim('dvzx2o')
      call HdfSerialReadReal2D(dsetname,filnam,dvzx2o,nx,ny)  
      dsetname = trim('ddnx3o')
      call HdfSerialReadReal2D(dsetname,filnam,ddnx2o,nx,ny)  
!     age of air: optional (older files, or iage switched on now)
      if(iage.eq.1) then
       if(HdfDsetExists(filnam,'qban')) then
        dsetname = trim('qban')
        call HdfSerialReadReal2D(dsetname,filnam,qban,nx,ny)
        dsetname = trim('ddax2o')
        call HdfSerialReadReal2D(dsetname,filnam,ddax2o,nx,ny)
       else
        qban(1:nx,1:ny) = dage(1:nx,1:ny,nzm)
        ddax2o = 0.0d0
       endif
      endif


      end subroutine read_outflow_vars
!================================================================================
      subroutine write_inflow_vars
      use param
      use outflow_vars
      IMPLICIT NONE
      character*30 :: dsetname,filnam


      filnam = trim('continua_inflow.h5')
      call HdfCreateBlankFile(filnam)
      dsetname = trim('qb1s')
      call HdfSerialWriteReal2D(dsetname,filnam,qb1s,nx,ny)  
      dsetname = trim('qb2s')
      call HdfSerialWriteReal2D(dsetname,filnam,qb2s,nx,ny)  
      dsetname = trim('qb3s')
      call HdfSerialWriteReal2D(dsetname,filnam,qb3s,nx,ny)  
      dsetname = trim('qbds')
      call HdfSerialWriteReal2D(dsetname,filnam,qbds,nx,ny)  


      end subroutine write_inflow_vars

!================================================================================

      subroutine write_outflow_vars
      use param
      use outflow_vars
      IMPLICIT NONE
      character*30 :: dsetname,filnam

      filnam = trim('continua_outflow.h5')
      call HdfCreateBlankFile(filnam)
      dsetname = trim('qb1n')
      call HdfSerialWriteReal2D(dsetname,filnam,qb1n,nx,ny)  
      dsetname = trim('qb2n')
      call HdfSerialWriteReal2D(dsetname,filnam,qb2n,nx,ny)  
      dsetname = trim('qb3n')
      call HdfSerialWriteReal2D(dsetname,filnam,qb3n,nx,ny)  
      dsetname = trim('qbdn')
      call HdfSerialWriteReal2D(dsetname,filnam,qbdn,nx,ny)  
      dsetname = trim('dvxx2o')
      call HdfSerialWriteReal2D(dsetname,filnam,dvxx2o,nx,ny)  
      dsetname = trim('dvyx2o')
      call HdfSerialWriteReal2D(dsetname,filnam,dvyx2o,nx,ny)  
      dsetname = trim('dvzx2o')
      call HdfSerialWriteReal2D(dsetname,filnam,dvzx2o,nx,ny)  
      dsetname = trim('ddnx3o')
      call HdfSerialWriteReal2D(dsetname,filnam,ddnx2o,nx,ny)  
      if(iage.eq.1) then
       dsetname = trim('qban')
       call HdfSerialWriteReal2D(dsetname,filnam,qban,nx,ny)
       dsetname = trim('ddax2o')
       call HdfSerialWriteReal2D(dsetname,filnam,ddax2o,nx,ny)
      endif

      end subroutine write_outflow_vars

!================================================================================

      subroutine HdfCreateBlankFile(filename)
      use hdf5
      implicit none
      character*30,intent(in) :: filename
      integer(HID_T) :: file_id
      integer :: hdf_error

      call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfCreateBlankFile

!====================================================================
      subroutine HdfSerialWriteReal2D(dsetname,filename,var,sx,sy)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sx,sy
      real(dp), dimension(sx,sy), intent(in) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset, filespace
      integer :: hdf_error
      integer(HSIZE_T) :: dims(2)
      logical :: fileexists


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sx
      dims(2)=sy

      call h5screate_simple_f(2, dims, filespace, hdf_error)

      call h5lexists_f(file_id,dsetname,fileexists,hdf_error)

      if(fileexists) call h5ldelete_f(file_id,dsetname,hdf_error)

      call h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE,  &
                      filespace, dset, hdf_error)


       call h5dwrite_f(dset, H5T_NATIVE_DOUBLE,  &
         var(1:sx,1:sy), dims, hdf_error)


      call h5dclose_f(dset, hdf_error)

      call h5sclose_f(filespace, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialWriteReal2D

!====================================================================
      subroutine HdfSerialReadReal2D(dsetname,filename,var,sx,sy)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sx,sy
      real(dp), dimension(sx,sy), intent(out) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset
      integer :: hdf_error
      integer(HSIZE_T) :: dims(2)


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sx
      dims(2)=sy

      call h5dopen_f(file_id, dsetname, dset, hdf_error)

      call h5dread_f(dset, H5T_NATIVE_DOUBLE, var, dims, hdf_error)

      call h5dclose_f(dset, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialReadReal2D
!====================================================================

      subroutine HdfStart
      use hdf5
      implicit none
      integer :: hdf_error

      call h5open_f(hdf_error)

      end subroutine HdfStart

!====================================================================
      subroutine HdfClose
      use hdf5
      implicit none
      integer :: hdf_error

      call h5close_f(hdf_error)

      end subroutine HdfClose
