      subroutine hdf_read_2d(filename,dsetname,ndx,ndy,var)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: ndx,ndy
      real(dp) :: var(ndx,ndy)
      integer(HID_T) :: file_id
      integer(HID_T) :: dset
      integer :: hdf_error, ndims
      integer(HSIZE_T) :: dims(2)

!RO   Set offsets and element counts

      ndims = 2
      dims(1)=ndx
      dims(2)=ndy


      call h5fopen_f(filename, H5F_ACC_RDONLY_F, file_id, hdf_error)

      call h5dopen_f(file_id, dsetname, dset, hdf_error)

      call h5dread_f(dset, H5T_NATIVE_DOUBLE, var, dims, hdf_error)

      call h5dclose_f(dset, hdf_error)

      call h5fclose_f(file_id, hdf_error)

      end subroutine hdf_read_2d

