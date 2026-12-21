!===========================================================
! Declaration of global variables
!***********************************************************      
      module param
        implicit none
!==========================================================			
!       read from input.nml (or bou.in), see ReadInputFile
!==========================================================
        integer   :: nx, ny, nz
        integer   :: nxmh
        integer   :: nsst, nwrit, nread, ntst, ireset
        real      :: tout,tmax
        real      :: zlen,strr,str3
        integer   :: istr,istr3
        integer   :: inslwn, inslws
        real      :: vel3uw,vel3lw,vel1uw,vel1lw
        real      :: xlen,ylen
        real      :: dt,resid,cflmax
        integer   :: starea
        real      :: tsta
        real      :: dtmax,cfllim 
        integer   :: nson,idtv
        integer   :: imovie, iray, infig
        real   :: tframe, cou, v3in, walltimemax
        character*50  stlfx

!=================================================
!       end of input file
!=================================================
        real :: time
!******* Grid parameters**************************
        real :: dx2,dx3,dx1
        real :: dx2q,dx3q,dx1q
!        
        real, allocatable, dimension(:) :: xc,xm
        real, allocatable, dimension(:) :: yc,ym,g2yc,g2ym
        real, allocatable, dimension(:) :: zz,zm,g3zc,g3zm
!====================================================
!******* QUANTITIES FOR DERIVATIVES******************
        real, allocatable, dimension(:) :: udx2c,udx2m
        real, allocatable, dimension(:) :: udx3c,udx3m
!==========================================================
!******* Grid indices**************************************
        integer, allocatable, dimension(:) :: imv,ipv
        integer, allocatable, dimension(:) :: jmv,jpv
        integer, allocatable, dimension(:) :: jpc,jmc
        integer, allocatable, dimension(:) :: imhv
        integer, allocatable, dimension(:) :: jmhv
        integer, allocatable, dimension(:) :: kmc,kpc,kmv,kpv,kup,kum
!===========================================================
!******* Metric coefficients *******************************
        real, allocatable, dimension(:) :: ap2j,ac2j,am2j
        real, allocatable, dimension(:) :: ap3j,ac3j,am3j
        real, allocatable, dimension(:) :: apscj,acscj,amscj

        real, allocatable, dimension(:) :: ap3ck,ac3ck,am3ck
        real, allocatable, dimension(:) :: ap3sk,ac3sk,am3sk
        real, allocatable, dimension(:) :: ap3ssk,ac3ssk,am3ssk
!============================================================
!******* Variables for FFTW and Poisson solver****************
        real, allocatable, dimension(:) :: trigx1
        real, allocatable, dimension(:) :: ak2,ap
        real, allocatable, dimension(:) :: ak1,ao
        real, allocatable, dimension(:) :: amphj,apphj,acphj
        real, allocatable, dimension(:) :: amphk,acphk,apphk
        integer*8 :: fwd_plan,bck_plan
!       DCT pressure solve, used when y is uniform (istr=0):
!       FFT in x, DCT-II/III in y, tridiagonal solve in z
        logical :: usedct = .false.
        integer*8 :: dct_fwd,dct_bck
        real, allocatable, dimension(:,:) :: dctbuf


!===========================================================
!******* Other variables ***********************************
        integer  :: nym, nzm, nxm
        real :: ren,pec,pra
        real :: pi
        real :: al,ga,ro
        real :: beta, betasc
        real :: temb   ! scalar value imposed in the IBM body
!       also from the input file (see ReadInputFile):
        real :: fconv     ! buoyancy: +fconv*dens in the vy equation
        integer :: iage   ! 1: solve the age of air (dage)
        integer :: istat  ! 1: accumulate 3D statistics after tsta
        real :: qqmax,qqtot
        real :: re
        real :: anusslow,anussupp
        integer :: ntime
        real, dimension(1:3) :: vmax
        real, dimension(1:3) :: gam,rom,alm
        logical :: ismaster = .false.
        logical :: flagmov = .false.
              
      end module param
      
!************* End of param module******************************
!===============================================================
!******* 2D arrays, dynamically allocated by each process*******
      module local_arrays
      use param
        implicit none
        real,allocatable,dimension(:,:,:) :: vx,vy,vz,dens
        real,allocatable,dimension(:,:,:) :: pr,rhs,hro
        real,allocatable,dimension(:,:,:) :: ru1,ru2,ru3,ruro
!       age of air (allocated only when iage=1): field, RK terms
        real,allocatable,dimension(:,:,:) :: dage,hag,ruag
        real,allocatable,dimension(:,:,:) :: qcap
        real,allocatable,dimension(:,:,:) :: dph,dq
      end module local_arrays

!===============================================================
      module stat_arrays
       implicit none
!      3D statistics (StatRoutines.F90): sums over timeint_cdsp
!      samples of the quantities named in statname, at cell centres
       integer :: nstat = 0
       real,allocatable, dimension(:,:,:,:) :: stat
       character(len=8), allocatable, dimension(:) :: statname
       integer :: timeint_cdsp
      end module stat_arrays
!=====================================================       
      module stat2_param
       implicit none
       integer :: idprobe1,idprobe2
       integer :: idslab1,idslab2,idslab3,idslab4,idslab5
       integer :: jprobe1,jprobe2,jprobe3
       real :: probez1,probez2,prober1,prober2,prober3,slabdumpz
      end module stat2_param
!=====================================================       
      module mpih
        implicit none
        include 'mpif.h'
        integer :: myid, numtasks, ierr
        integer, parameter :: master=0
        integer :: MDP = MPI_DOUBLE_PRECISION
        integer :: STATUS(MPI_STATUS_SIZE,4)
        integer :: req(1:4)
        integer(kind=MPI_OFFSET_KIND) :: disp, offset
      end module mpih
      
      module mpi_param
        implicit none
        integer :: istart,iend,jstart,jend, kstart,kend
        integer :: jstartp,jendp
        integer :: di,dj,dk,mydata,mydatam
        integer :: djp
        integer, allocatable, dimension(:) :: offseti,offsetj,offsetk
        integer, allocatable, dimension(:) :: offsetjp
        integer, allocatable, dimension(:) :: counti,countj,countk
        integer, allocatable, dimension(:) :: countjp
        integer, allocatable, dimension(:) :: countf
        integer(8), allocatable, dimension(:) :: offsetf 
      end module mpi_param
!====================================================
      module lapack_blas
        implicit none
        double precision, allocatable, dimension(:) :: wr
        double precision, allocatable, dimension(:,:) :: zmm,zmmt
 
      end module lapack_blas
!====================================================
      module outflow_vars
        implicit none
        real :: qinf, qout
        real, allocatable, dimension(:,:) :: qb1s, qb1n
        real, allocatable, dimension(:,:) :: dqb1s, dqb1n
        real, allocatable, dimension(:,:) :: qb2s, qb2n
        real, allocatable, dimension(:,:) :: dqb2s, dqb2n
        real, allocatable, dimension(:,:) :: qb3s, qb3n
        real, allocatable, dimension(:,:) :: dqb3s, dqb3n
        real, allocatable, dimension(:,:) :: qbds, qbdn
        real, allocatable, dimension(:,:) :: dqbds, dqbdn
        real, allocatable, dimension(:,:) :: dvxx2o, dvyx2o
        real, allocatable, dimension(:,:) :: dvzx2o,ddnx2o
!       age of air at the inflow (always 0) and outflow, its
!       increments and the outflow BC history
        real, allocatable, dimension(:,:) :: qbas, qban, dqbas, dqban
        real, allocatable, dimension(:,:) :: ddax2o

      end module outflow_vars

!====================================================
      module ibm_param
        use param
        implicit none
        integer :: npunt,npunr,npunz,npund
        integer :: nbfx
        integer :: niix, nifx, njix, njfx, nkix, nkfx
        real,allocatable,dimension(:,:,:) :: forclo
!       STL triangles (vertices x1,y1,z1,...,z3), nbfx of them, and the
!       sum of all vertex coordinates (identifies the STL in ray.data)
        real,allocatable,dimension(:,:) :: xyzbfx
        real :: stlsum
        real, allocatable, dimension(:,:) :: plth1, plth2
        real, allocatable, dimension(:,:) :: kpllo,kplup
!       IBM point lists of this rank's slab, component l=1..4:
!       forcing points indgeo(l,n,:), their interpolation neighbours
!       indgeoe(l,n,:) and weights distb(l,n), n=1..npunfx(l);
!       inside points indgeoee(l,n,:), n=1..npunifx(l).
!       They grow as points are added (ibm_reserve) and are trimmed to
!       the final counts once the setup is done (ibm_trim).
        integer,allocatable,dimension(:,:,:) :: indgeo, indgeoe, indgeoee
        real,allocatable,dimension(:,:) :: distb
        integer,dimension(4) :: npunifx,npunfx
        integer :: capf=0, capi=0

      contains

!       make room for nf forcing points and ni inside points per component
        subroutine ibm_reserve(nf,ni)
        integer, intent(in) :: nf,ni
        integer :: newc
        integer, allocatable :: ti(:,:,:)
        real, allocatable :: tr(:,:)
        if(nf.gt.capf) then
         newc = max(nf,2*capf,1024)
         allocate(ti(4,newc,3)); ti = 0
         if(capf.gt.0) ti(:,1:capf,:) = indgeo(:,1:capf,:)
         call move_alloc(ti,indgeo)
         allocate(ti(4,newc,3)); ti = 0
         if(capf.gt.0) ti(:,1:capf,:) = indgeoe(:,1:capf,:)
         call move_alloc(ti,indgeoe)
         allocate(tr(4,newc)); tr = 0.0d0
         if(capf.gt.0) tr(:,1:capf) = distb(:,1:capf)
         call move_alloc(tr,distb)
         capf = newc
        end if
        if(ni.gt.capi) then
         newc = max(ni,2*capi,1024)
         allocate(ti(4,newc,3)); ti = 0
         if(capi.gt.0) ti(:,1:capi,:) = indgeoee(:,1:capi,:)
         call move_alloc(ti,indgeoee)
         capi = newc
        end if
        end subroutine ibm_reserve

!       shrink the lists to the final counts (at least 1 entry)
        subroutine ibm_trim
        integer :: nf,ni
        integer, allocatable :: ti(:,:,:)
        real, allocatable :: tr(:,:)
        call ibm_reserve(1,1)
        nf = max(maxval(npunfx),1)
        ni = max(maxval(npunifx),1)
        if(nf.lt.capf) then
         allocate(ti(4,nf,3)); ti = indgeo(:,1:nf,:)
         call move_alloc(ti,indgeo)
         allocate(ti(4,nf,3)); ti = indgeoe(:,1:nf,:)
         call move_alloc(ti,indgeoe)
         allocate(tr(4,nf)); tr = distb(:,1:nf)
         call move_alloc(tr,distb)
         capf = nf
        end if
        if(ni.lt.capi) then
         allocate(ti(4,ni,3)); ti = indgeoee(:,1:ni,:)
         call move_alloc(ti,indgeoee)
         capi = ni
        end if
        end subroutine ibm_trim

      end module ibm_param
!====================================================
      module ibm_mask
!       Masks of the points where the IBM imposes the value of
!       component l (1=vx, 2=vy, 3=vz, 4=dens): forcing points and
!       inside points. The implicit solves replace these rows by the
!       identity so that the imposed value is not diffused.
        implicit none
!       ibmk(i,j,k,l)  : slab layout (1:nx,1:ny,kstart:kend)
!       ibmkt(k,i,j,l) : transposed layout (1:nz,1:nx,jstart:jend)
        logical, allocatable, dimension(:,:,:,:) :: ibmk, ibmkt
!       line flags: a line contains at least one masked point
        logical, allocatable, dimension(:,:,:) :: lmx, lmy, lmz
      end module ibm_mask
!====================================================
!====================================================

