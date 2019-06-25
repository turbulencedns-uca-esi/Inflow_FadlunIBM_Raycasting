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

      call AllocateReal1DArray(xc,1,n1)
      call AllocateReal1DArray(xm,1,n1)
      call AllocateReal1DArray(yc,1,n2)
      call AllocateReal1DArray(ym,1,n2)
      call AllocateReal1DArray(zz,1,n3)
      call AllocateReal1DArray(zm,1,n3)

      call AllocateReal1DArray(g2yc,1,n2)
      call AllocateReal1DArray(g2ym,1,n2)
      call AllocateReal1DArray(g3zc,1,n3)
      call AllocateReal1DArray(g3zm,1,n3)

      call AllocateReal1DArray(udx2c,1,n2)
      call AllocateReal1DArray(udx2m,1,n2)
      call AllocateReal1DArray(udx3c,1,n3)
      call AllocateReal1DArray(udx3m,1,n3)

      call AllocateInt1DArray(imv,1,n1)
      call AllocateInt1DArray(ipv,1,n1)
      call AllocateInt1DArray(jmv,1,n2)
      call AllocateInt1DArray(jpv,1,n2)
      call AllocateInt1DArray(kmv,1,n3)
      call AllocateInt1DArray(kpv,1,n3)

      call AllocateInt1DArray(imhv,1,n1+1)
      call AllocateInt1DArray(jmhv,1,n2+1)
      call AllocateInt1DArray(jpc,1,n2)
      call AllocateInt1DArray(jmc,1,n2)
      call AllocateInt1DArray(kmc,1,n3)
      call AllocateInt1DArray(kpc,1,n3)
      call AllocateInt1DArray(kup,1,n3)
      call AllocateInt1DArray(kum,1,n3)

      call AllocateReal1DArray(ap2j,1,n2)
      call AllocateReal1DArray(ac2j,1,n2)
      call AllocateReal1DArray(am2j,1,n2)
      call AllocateReal1DArray(ap3j,1,n2)
      call AllocateReal1DArray(ac3j,1,n2)
      call AllocateReal1DArray(am3j,1,n2)
      call AllocateReal1DArray(apscj,1,n2)
      call AllocateReal1DArray(acscj,1,n2)
      call AllocateReal1DArray(amscj,1,n2)

      call AllocateReal1DArray(ap3ck,1,n3)
      call AllocateReal1DArray(ac3ck,1,n3)
      call AllocateReal1DArray(am3ck,1,n3)
      call AllocateReal1DArray(ap3sk,1,n3)
      call AllocateReal1DArray(ac3sk,1,n3)
      call AllocateReal1DArray(am3sk,1,n3)
      call AllocateReal1DArray(ap3ssk,1,n3)
      call AllocateReal1DArray(ac3ssk,1,n3)
      call AllocateReal1DArray(am3ssk,1,n3)

      call AllocateReal1DArray(ak1,1,n1)
      call AllocateReal1DArray(ak2,1,n2)

      call AllocateReal1DArray(ao,1,n1)
      call AllocateReal1DArray(ap,1,n2)

      call AllocateReal1DArray(amphj,1,n2)
      call AllocateReal1DArray(acphj,1,n2)
      call AllocateReal1DArray(apphj,1,n2)
      call AllocateReal1DArray(amphk,1,n3)
      call AllocateReal1DArray(acphk,1,n3)
      call AllocateReal1DArray(apphk,1,n3)

      call AllocateReal2DArray(qb1s,1,n1,1,n2)
      call AllocateReal2DArray(qb1n,1,n1,1,n2)
      call AllocateReal2DArray(qb2s,1,n1,1,n2)
      call AllocateReal2DArray(qb2n,1,n1,1,n2)
      call AllocateReal2DArray(qb3s,1,n1,1,n2)
      call AllocateReal2DArray(qb3n,1,n1,1,n2)
      call AllocateReal2DArray(qbds,1,n1,1,n2)
      call AllocateReal2DArray(qbdn,1,n1,1,n2)

      call AllocateReal2DArray(dqb1s,1,n1,1,n2)
      call AllocateReal2DArray(dqb1n,1,n1,1,n2)
      call AllocateReal2DArray(dqb2s,1,n1,1,n2)
      call AllocateReal2DArray(dqb2n,1,n1,1,n2)
      call AllocateReal2DArray(dqb3s,1,n1,1,n2)
      call AllocateReal2DArray(dqb3n,1,n1,1,n2)
      call AllocateReal2DArray(dqbds,1,n1,1,n2)
      call AllocateReal2DArray(dqbdn,1,n1,1,n2)

      call AllocateReal2DArray(dvxx2o,1,n1,1,n2)
      call AllocateReal2DArray(dvyx2o,1,n1,1,n2)
      call AllocateReal2DArray(dvzx2o,1,n1,1,n2)
      call AllocateReal2DArray(ddnx2o,1,n1,1,n2)

      call AllocateReal1DArray(wr,1,n3)
      call AllocateReal2DArray(zmm,1,n3,1,n3)
      call AllocateReal2DArray(zmmt,1,n3,1,n3)

      call AllocateReal2DArray(plth1,1,n1,1,n2)
      call AllocateReal2DArray(plth2,1,n1,1,n2)
      call AllocateReal2DArray(kpllo,1,n1,1,n2)
      call AllocateReal2DArray(kplup,1,n1,1,n2)

      call AllocateReal2DArray(vx_me,1,n2m,kstart,kend)
      call AllocateReal2DArray(vy_me,1,n2m,kstart,kend)
      call AllocateReal2DArray(vz_me,1,n2m,kstart,kend)

      call AllocateReal2DArray(vx_rms,1,n2m,kstart,kend)
      call AllocateReal2DArray(vy_rms,1,n2m,kstart,kend)
      call AllocateReal2DArray(vz_rms,1,n2m,kstart,kend)

      call AllocateReal3DArray(vx,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vy,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vz,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(dens,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(pr,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(dph,1,n1+1,1,n2+1,kstart-1,kend+1)

      call AllocateReal3DArray(rhs,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(dq,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(ru1,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(ru2,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(ru3,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(ruro,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(hro,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(qcap,1,n1,1,n2,kstart,kend)

      return                                                            
      end                                                               
