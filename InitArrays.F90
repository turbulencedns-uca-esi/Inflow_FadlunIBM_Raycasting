!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: InitArrays.F90                                 !
!    CONTAINS: subroutine InitArrays                      !
!                                                         ! 
!    PURPOSE: Initialization routine. Sets to zero all    !
!     variables used in the code                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 
      subroutine InitArrays
      use param
      use mpi_param, only: kstart,kend
      use ibm_param
      use local_arrays
      use stat_arrays
      use outflow_vars
      use lapack_blas
      use AuxiliaryRoutines
      implicit none

      call AllocateReal1DArray(xc,1,nx)
      call AllocateReal1DArray(xm,1,nx)
      call AllocateReal1DArray(yc,1,ny)
      call AllocateReal1DArray(ym,1,ny)
      call AllocateReal1DArray(zz,1,nz)
      call AllocateReal1DArray(zm,1,nz)

      call AllocateReal1DArray(g2yc,1,ny)
      call AllocateReal1DArray(g2ym,1,ny)
      call AllocateReal1DArray(g3zc,1,nz)
      call AllocateReal1DArray(g3zm,1,nz)

      call AllocateReal1DArray(udx2c,1,ny)
      call AllocateReal1DArray(udx2m,1,ny)
      call AllocateReal1DArray(udx3c,1,nz)
      call AllocateReal1DArray(udx3m,1,nz)

      call AllocateInt1DArray(imv,1,nx)
      call AllocateInt1DArray(ipv,1,nx)
      call AllocateInt1DArray(jmv,1,ny)
      call AllocateInt1DArray(jpv,1,ny)
      call AllocateInt1DArray(kmv,1,nz)
      call AllocateInt1DArray(kpv,1,nz)

      call AllocateInt1DArray(imhv,1,nx+1)
      call AllocateInt1DArray(jmhv,1,ny+1)
      call AllocateInt1DArray(jpc,1,ny)
      call AllocateInt1DArray(jmc,1,ny)
      call AllocateInt1DArray(kmc,1,nz)
      call AllocateInt1DArray(kpc,1,nz)
      call AllocateInt1DArray(kup,1,nz)
      call AllocateInt1DArray(kum,1,nz)

      call AllocateReal1DArray(ap2j,1,ny)
      call AllocateReal1DArray(ac2j,1,ny)
      call AllocateReal1DArray(am2j,1,ny)
      call AllocateReal1DArray(ap3j,1,ny)
      call AllocateReal1DArray(ac3j,1,ny)
      call AllocateReal1DArray(am3j,1,ny)
      call AllocateReal1DArray(apscj,1,ny)
      call AllocateReal1DArray(acscj,1,ny)
      call AllocateReal1DArray(amscj,1,ny)

      call AllocateReal1DArray(ap3ck,1,nz)
      call AllocateReal1DArray(ac3ck,1,nz)
      call AllocateReal1DArray(am3ck,1,nz)
      call AllocateReal1DArray(ap3sk,1,nz)
      call AllocateReal1DArray(ac3sk,1,nz)
      call AllocateReal1DArray(am3sk,1,nz)
      call AllocateReal1DArray(ap3ssk,1,nz)
      call AllocateReal1DArray(ac3ssk,1,nz)
      call AllocateReal1DArray(am3ssk,1,nz)

      call AllocateReal1DArray(ak1,1,nx)
      call AllocateReal1DArray(ak2,1,ny)

      call AllocateReal1DArray(ao,1,nx)
      call AllocateReal1DArray(ap,1,ny)

      call AllocateReal1DArray(amphj,1,ny)
      call AllocateReal1DArray(acphj,1,ny)
      call AllocateReal1DArray(apphj,1,ny)
      call AllocateReal1DArray(amphk,1,nz)
      call AllocateReal1DArray(acphk,1,nz)
      call AllocateReal1DArray(apphk,1,nz)

      call AllocateReal2DArray(qb1s,1,nx,1,ny)
      call AllocateReal2DArray(qb1n,1,nx,1,ny)
      call AllocateReal2DArray(qb2s,1,nx,1,ny)
      call AllocateReal2DArray(qb2n,1,nx,1,ny)
      call AllocateReal2DArray(qb3s,1,nx,1,ny)
      call AllocateReal2DArray(qb3n,1,nx,1,ny)
      call AllocateReal2DArray(qbds,1,nx,1,ny)
      call AllocateReal2DArray(qbdn,1,nx,1,ny)

      call AllocateReal2DArray(dqb1s,1,nx,1,ny)
      call AllocateReal2DArray(dqb1n,1,nx,1,ny)
      call AllocateReal2DArray(dqb2s,1,nx,1,ny)
      call AllocateReal2DArray(dqb2n,1,nx,1,ny)
      call AllocateReal2DArray(dqb3s,1,nx,1,ny)
      call AllocateReal2DArray(dqb3n,1,nx,1,ny)
      call AllocateReal2DArray(dqbds,1,nx,1,ny)
      call AllocateReal2DArray(dqbdn,1,nx,1,ny)

      call AllocateReal2DArray(dvxx2o,1,nx,1,ny)
      call AllocateReal2DArray(dvyx2o,1,nx,1,ny)
      call AllocateReal2DArray(dvzx2o,1,nx,1,ny)
      call AllocateReal2DArray(ddnx2o,1,nx,1,ny)
      call AllocateReal2DArray(qbas,1,nx,1,ny)
      call AllocateReal2DArray(qban,1,nx,1,ny)
      call AllocateReal2DArray(dqbas,1,nx,1,ny)
      call AllocateReal2DArray(dqban,1,nx,1,ny)
      call AllocateReal2DArray(ddax2o,1,nx,1,ny)

      call AllocateReal1DArray(wr,1,nz)
      call AllocateReal2DArray(zmm,1,nz,1,nz)
      call AllocateReal2DArray(zmmt,1,nz,1,nz)

      call AllocateReal2DArray(plth1,1,nx,1,ny)
      call AllocateReal2DArray(plth2,1,nx,1,ny)
      call AllocateReal2DArray(kpllo,1,nx,1,ny)
      call AllocateReal2DArray(kplup,1,nx,1,ny)

      call AllocateReal3DArray(vx,1,nx,1,ny,kstart-1,kend+1)
      call AllocateReal3DArray(vy,1,nx,1,ny,kstart-1,kend+1)
      call AllocateReal3DArray(vz,1,nx,1,ny,kstart-1,kend+1)
      call AllocateReal3DArray(dens,1,nx,1,ny,kstart-1,kend+1)
      call AllocateReal3DArray(pr,1,nx,1,ny,kstart-1,kend+1)
      call AllocateReal3DArray(dph,1,nx+1,1,ny,kstart-1,kend+1)

      call AllocateReal3DArray(rhs,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(dq,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(ru1,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(ru2,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(ru3,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(ruro,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(hro,1,nx,1,ny,kstart,kend)
      call AllocateReal3DArray(qcap,1,nx,1,ny,kstart,kend)

      if(iage.eq.1) then
       call AllocateReal3DArray(dage,1,nx,1,ny,kstart-1,kend+1)
       call AllocateReal3DArray(hag,1,nx,1,ny,kstart,kend)
       call AllocateReal3DArray(ruag,1,nx,1,ny,kstart,kend)
      endif

      return                                                            
      end                                                               
