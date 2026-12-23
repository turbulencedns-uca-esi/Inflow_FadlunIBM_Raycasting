!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: InitPressureSolver.F90                         !
!    CONTAINS: subroutine InitPressureSolver              !
!                                                         ! 
!    PURPOSE: Initialization routines. Compute the metric !
!     terms and modified wavenumbers for the pressure     !
!     correction                                          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine InitPressureSolver
      use param
      use lapack_blas
      implicit none
      integer FFTW_EXHAUSTIVE
      parameter(FFTW_EXHAUSTIVE=64)
      integer FFTW_MEASURE,FFTW_REDFT10,FFTW_REDFT01
      parameter(FFTW_MEASURE=0,FFTW_REDFT10=5,FFTW_REDFT01=4)
      integer dctn(1),dctk(1)
      integer ic,jc,j,k,kc,i,jp,km,kp
      integer nymp, nymh, nxmp

      real(dp) :: ugmmm,a33icc,a33icp
      real(dp) :: a22icc,a22icp,ac2
      real(dp) ::     xr(nxm)
      complex(dp) ::  xa(nxmh)
      integer LDB,LDC
      CHARACTER  JOBVL, JOBVR
      INTEGER    LDA, LDVL, LDVR, NRHS
      INTEGER    LWMAX
      INTEGER          INFO, LWORK
      real(dp), allocatable, dimension(:,:) :: vl, vr
      real(dp), allocatable, dimension(:) :: wi, worke
      real(dp) bmmt( nz, nz )
      integer :: kcp,kcm,mw 
      integer   IPIV( nz )
#ifdef _OPENMP
      integer :: nt,fftw_info
#endif

      LDA = nz 
      LDVL = 1
      LDVR = nz
      LDB = nz
      LDC = nz
      LWMAX = nz*nz

      allocate(vl(LDVL, nz))
      allocate(vr(LDVR, nz))
      allocate(wi(nz))
      allocate(worke(lwmax))
    
!RO   Initialize tridiagonal matrix coefficients
!
!
!   tridiagonal matrix coefficients at each k and i
!   x1 and x3 cartesian coordinates
!
!

      do jc=1,nym
        jp=jpv(jc)
        a22icc=jmc(jc)*dx2q/g2yc(jc)
        a22icp=jpc(jc)*dx2q/g2yc(jp)
        ac2=-(a22icc+a22icp)
        ugmmm=1.0d0/g2ym(jc)
        amphj(jc)=a22icc*ugmmm
        apphj(jc)=a22icp*ugmmm
        acphj(jc)=-(amphj(jc)+apphj(jc))
      end do

      do kc=1,nzm
        km=kmv(kc)
        kp=kpv(kc)
        a33icc=kmc(kc)*dx3q/g3zc(kc)
        a33icp=kpc(kc)*dx3q/g3zc(kp)
        ugmmm=1.0d0/g3zm(kc)
        amphk(kc)=a33icc*ugmmm
        apphk(kc)=a33icp*ugmmm
        acphk(kc)=-(amphk(kc)+apphk(kc))
      enddo

!RO   Initialize FFTW

      nxmp=nxmh+1
      nymh=nym/2+1
      nymp=nymh+1

!     wave number definition
!
!     If there is an outflow condition, a cosine transform is used
!     which requires doubling of the wavelength
!

      do i=1,nxmh
        ao(i)=(i-1)*2.0d0*pi
      enddo
      do i=nxmp,nxm
        ao(i)=-(nxm-i+1)*2.0d0*pi
      enddo
      do i=1,nxm
        ak1(i)=2.d0*(1.d0-dcos(ao(i)/nxm))*(real(nxm,dp)/xlen)**2
      end do

      do j=1,nymh
        ap(j)=(j-1)*2.d0*pi
      enddo
      do j=nymp,nym
        ap(j)=-(nym-j+1)*2.d0*pi
      enddo
      do j=1,nym
        ak2(j)=2.d0*(1.d0-dcos(ap(j)/nym))*(real(nym,dp)/ylen)**2
      enddo

#ifdef _OPENMP
      nt = 0
!$OMP  PARALLEL &
!$OMP  REDUCTION(+:nt)
      nt = nt + 1
!$OMP  END PARALLEL
      call dfftw_init_threads(fftw_info)
      if(fftw_info.eq.0) write(*,*) "ERROR: FFTW THREAD INIT FAIL"
      call dfftw_plan_with_nthreads(nt)
#endif

      call dfftw_plan_dft_r2c_1d(fwd_plan,nxm,xr,xa,FFTW_EXHAUSTIVE)
      call dfftw_plan_dft_c2r_1d(bck_plan,nxm,xr,xa,FFTW_EXHAUSTIVE)

!RO   Uniform y grid: the y Laplacian with Neumann walls is diagonalised
!     by a DCT (eigenvalues -ak2), so the pressure is solved with an FFT
!     in x, a DCT in y and a tridiagonal solve in z (SolvePressureDCT).
!     The z eigendecomposition below is then not needed.

      usedct = (istr.eq.0)
      if(usedct) then
        do j=1,nym
          ak2(j)=2.d0*(1.d0-dcos(pi*real(j-1,dp)/real(nym,dp)))*dx2q
        end do
!       DCT along y of all nx+1 (packed complex) x-modes of a plane,
!       dctbuf(i,j): j has stride nx+1
        allocate(dctbuf(1:nx+1,1:nym))
        dctn(1)=nym
        dctk(1)=FFTW_REDFT10
        call dfftw_plan_many_r2r(dct_fwd,1,dctn,nx+1, &
                 dctbuf,dctn,nx+1,1,dctbuf,dctn,nx+1,1, &
                 dctk,FFTW_MEASURE)
        dctk(1)=FFTW_REDFT01
        call dfftw_plan_many_r2r(dct_bck,1,dctn,nx+1, &
                 dctbuf,dctn,nx+1,1,dctbuf,dctn,nx+1,1, &
                 dctk,FFTW_MEASURE)
        dctbuf = 0.0d0
        deallocate(vl,vr,wi,worke)
        return
      endif

!RO   Initialize Tensor Solver

!RO   Lapack initialization block

      do j=1,nzm
        do k=1,nzm
          bmmt(j,k)=0.0d0
          zmm(j,k)=0.0d0
          zmmt(j,k)=0.0d0
          if (j.eq.k) then
            bmmt(j,k)=1.0d0
            zmm(j,k)=1.0d0
            zmmt(j,k)=1.0d0
          end if
        enddo
      enddo 

!
!     Query the optimal workspace.
!
      LWORK = -1
      CALL DGEEV('N','V',nzm, bmmt,LDA,WR,WI,VL, LDVL, &
                  VR, LDVR, worke, LWORK, INFO )
      mw = MIN( LWMAX, INT( worke( 1 ) ) )
      LWORK = nz*nz
      !write(*,*)"Hello",worke(1)

      if(mw.gt.LWORK) then
        write(6,*) ' WARNING THE ARRAY W HAS INSUFFICIENT '
        write(6,*) ' DIMENSIONS : mw = ',mw
      end if

      do kc = 1, nzm
         bmmt(kc,kc) = acphk(kc)
         kcp = kc+1
         if (kcp.le.nzm) bmmt(kc,kcp) = apphk(kc)
         kcm = kc-1
         if (kcm.ge.1) bmmt(kc,kcm) = amphk(kc) 
      end do

!
!     Solve eigenproblem.
!
      CALL DGEEV( 'N', 'V', nzm, bmmt, LDA, WR, WI, VL, LDVL, &
                  VR, LDVR, WORKE, LWORK, INFO )


      do jc = 1,nzm
       do ic = 1,nzm
         zmm(ic,jc) = VR(ic,jc)
       end do
      end do


!
!     Check for convergence.
!
      IF( INFO.GT.0 ) THEN
         WRITE(*,*)'The algorithm failed to compute eigenvalues.'
         STOP
      END IF


      CALL DGESV( nzm, nzm, vr, LDA, IPIV, zmmt, LDB, INFO )

!
!     Check for the exact singularity.
!
      IF( INFO.GT.0 ) THEN
         WRITE(*,*)'The diagonal element of the triangular factor of A,'
         WRITE(*,*)'U(',INFO,',',INFO,') is zero, so that'
         WRITE(*,*)'A is singular; the solution could not be computed.'
         STOP
      END IF

      deallocate(vl,vr,wi,worke)

      return
      end
      
