!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile                   !
!                                                         !
!    PURPOSE: Read the run parameters from input.nml      !
!     (Fortran namelist), or from the older bou.in        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!     input.nml holds the groups below, in any order; inside a group
!     the entries are name = value, in any order, and "!" starts a
!     comment. Entries left out keep the default given here; only the
!     grid sizes and lengths, reynolds and dt are required. A misspelt
!     name stops the run with a message.
!
!       &grid      nxm, nym, nzm, xlen, ylen, zlen,
!                  istr_y, str_y, istr_z, str_z       (grid stretching)
!       &timestep  dt, ntst, tmax, walltimemax, tout, idtv, dtmax,
!                  cflmax, cfllim, resid, nsst
!       &physics   reynolds, prandtl, fconv, vzin, cou
!       &walls     noslip_lower, noslip_upper, vx_lower, vx_upper,
!                  vz_lower, vz_upper
!       &scalars   temb, iage
!       &geometry  iray, stlfile
!       &run       nread, ireset
!       &output    imovie, tframe, istat, tsta, staread
!
!     Without input.nml the code reads bou.in in the old fixed layout.
!     Either way rank 0 writes the values used to input_used.nml, which
!     can be renamed to input.nml (this converts an old bou.in).
!     walltimemax is in hours in input.nml, and in seconds in bou.in.

      subroutine ReadInputFile
      use param
      implicit none
      integer :: u, ios
      logical :: ex, missing
      character(len=4) :: dummy
      character(len=256) :: msg

!     namelist entries (names as the user sees them)
      integer :: istr_y, istr_z, noslip_lower, noslip_upper, staread
      real(dp) :: str_y, str_z, reynolds, prandtl, vzin
      real(dp) :: vx_lower, vx_upper, vz_lower, vz_upper
      character(len=50) :: stlfile

      namelist /grid/ nxm, nym, nzm, xlen, ylen, zlen, &
                      istr_y, str_y, istr_z, str_z
      namelist /timestep/ dt, ntst, tmax, walltimemax, tout, idtv, dtmax, &
                      cflmax, cfllim, resid, nsst
      namelist /physics/ reynolds, prandtl, fconv, vzin, cou
      namelist /walls/ noslip_lower, noslip_upper, vx_lower, vx_upper, &
                       vz_lower, vz_upper
      namelist /scalars/ temb, iage
      namelist /geometry/ iray, stlfile
      namelist /run/ nread, ireset
      namelist /output/ imovie, tframe, istat, tsta, staread

!     defaults (-1: required)
      nxm = -1; nym = -1; nzm = -1
      xlen = -1.0d0; ylen = -1.0d0; zlen = -1.0d0
      istr_y = 0; str_y = 0.0d0; istr_z = 0; str_z = 0.0d0
      dt = -1.0d0
      ntst = huge(1)/2
      tmax = 1.0d30
      walltimemax = 1.0d10       ! hours
      tout = 1.0d0
      idtv = 1
      dtmax = -1.0d0               ! -1: same as dt
      cflmax = 0.6d0
      cfllim = 1.0d0
      resid = 1.0d-2
      nsst = 3
      reynolds = -1.0d0
      prandtl = 1.0d0
      fconv = 0.0d0
      vzin = 1.0d0
      cou = 0.4d0
      noslip_lower = 1; noslip_upper = 1
      vx_lower = 0.0d0; vx_upper = 0.0d0; vz_lower = 0.0d0; vz_upper = 0.0d0
      temb = 0.0d0
      iage = 0
      iray = 1
      stlfile = ' '
      nread = 0
      ireset = 0
      imovie = 0
      tframe = 1.0d0
      istat = 0
      tsta = 0.0d0
      staread = 0
      infig = 0
      nwrit = 1

      inquire(file='input.nml', exist=ex)
      if(ex) then

       open(newunit=u, file='input.nml', status='old', action='read')
       missing = .false.
       call ReadGroup('grid'); if(ios.lt.0) missing = .true.
       call ReadGroup('timestep')
       call ReadGroup('physics')
       call ReadGroup('walls')
       call ReadGroup('scalars')
       call ReadGroup('geometry')
       call ReadGroup('run')
       call ReadGroup('output')
       close(u)
       if(missing .or. nxm.le.0 .or. nym.le.0 .or. nzm.le.0 .or. &
          xlen.le.0 .or. ylen.le.0 .or. zlen.le.0) then
        if(ismaster) write(6,*) 'input.nml: &grid needs nxm, nym, nzm, ', &
                                'xlen, ylen and zlen'
        call MpiAbort
       endif
       if(reynolds.le.0 .or. dt.le.0) then
        if(ismaster) write(6,*) 'input.nml: reynolds (&physics) and ', &
                                'dt (&timestep) are required'
        call MpiAbort
       endif
       if(dtmax.le.0) dtmax = dt
       if(ismaster) write(6,*) 'Parameters read from input.nml'

      else

       inquire(file='bou.in', exist=ex)
       if(.not.ex) then
        if(ismaster) write(6,*) 'Neither input.nml nor bou.in found'
        call MpiAbort
       endif
       open(newunit=u, file='bou.in', status='old', action='read')
       read(u,301) dummy
       read(u,*) nxm,nym,nzm,nsst,nwrit,nread
       read(u,301) dummy
       read(u,*) ntst,tout,tmax,ireset,walltimemax
       walltimemax = walltimemax/3600.d0    ! in seconds in bou.in
       read(u,301) dummy
       read(u,*) xlen,ylen,istr_y,str_y
       read(u,301) dummy
       read(u,*) zlen,istr_z,str_z
       read(u,301) dummy
       read(u,*) reynolds,prandtl,dt,resid,cflmax
       read(u,301) dummy
       read(u,*) tsta,staread
       read(u,301) dummy
       read(u,*) idtv,dtmax,cfllim
       read(u,301) dummy
       read(u,*) imovie, tframe
       read(u,301) dummy
       read(u,*) cou, vzin
       read(u,301) dummy
       read(u,*) noslip_upper,noslip_lower,vz_lower,vz_upper, &
                 vx_lower,vx_upper
       read(u,301) dummy
       read(u,*) infig, iray
       read(u,301) dummy
       read(u,*) stlfile
!      optional: TEMB, then FCONV IAGE ISTAT (header + value lines)
       read(u,301,iostat=ios) dummy
       if(ios.eq.0) read(u,*,iostat=ios) temb
       if(ios.ne.0) temb = 0.0d0
       if(ios.eq.0) read(u,301,iostat=ios) dummy
       if(ios.eq.0) then
        read(u,*,iostat=ios) fconv, iage, istat
        if(ios.ne.0) then
         fconv = 0.0d0
         iage = 0
         istat = 0
        endif
       endif
301    format(a4)
       close(u)
       if(ismaster) write(6,*) 'Parameters read from bou.in (old ', &
          'format); input_used.nml has them as a namelist'

      endif

!     copy to the internal names
      istr = istr_y;  strr = str_y
      istr3 = istr_z; str3 = str_z
      ren = reynolds; pra = prandtl
      v3in = vzin
      inslws = noslip_lower; inslwn = noslip_upper
      vel1lw = vx_lower; vel1uw = vx_upper
      vel3lw = vz_lower; vel3uw = vz_upper
      stlfx = stlfile
      starea = staread

!     record what was used
      if(ismaster) then
       open(newunit=u, file='input_used.nml', status='replace', &
            delim='apostrophe')
       write(u,'(a)') '! parameters of this run (rename to input.nml to reuse)'
       write(u, nml=grid)
       write(u, nml=timestep)
       write(u, nml=physics)
       write(u, nml=walls)
       write(u, nml=scalars)
       write(u, nml=geometry)
       write(u, nml=run)
       write(u, nml=output)
       close(u)
      endif

      walltimemax = walltimemax*3600.d0

      call MpiBarrier

      pec = ren*pra   ! Peclet = Re*Pr (diffusivity = 1/(Re*Pr))
      pi=2.d0*dasin(1.d0)

      nx=nxm+1
      ny=nym+1
      nz=nzm+1
      nxmh=nxm/2+1

      if(imovie.eq.1) flagmov = .true.

      return

      contains

!     read one group; a missing group keeps its defaults (ios<0), a
!     bad entry stops the run
      subroutine ReadGroup(name)
      character(*), intent(in) :: name
      rewind(u)
      msg = ' '
      select case(name)
       case('grid');     read(u, nml=grid,     iostat=ios, iomsg=msg)
       case('timestep'); read(u, nml=timestep, iostat=ios, iomsg=msg)
       case('physics');  read(u, nml=physics,  iostat=ios, iomsg=msg)
       case('walls');    read(u, nml=walls,    iostat=ios, iomsg=msg)
       case('scalars');  read(u, nml=scalars,  iostat=ios, iomsg=msg)
       case('geometry'); read(u, nml=geometry, iostat=ios, iomsg=msg)
       case('run');      read(u, nml=run,      iostat=ios, iomsg=msg)
       case('output');   read(u, nml=output,   iostat=ios, iomsg=msg)
      end select
      if(ios.gt.0) then
       if(ismaster) write(6,*) 'input.nml, group &', name, ': ', trim(msg)
       call MpiAbort
      endif
      end subroutine ReadGroup

      end subroutine ReadInputFile
