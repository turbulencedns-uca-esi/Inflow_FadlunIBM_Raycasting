!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile                   !
!                                                         ! 
!    PURPOSE: Read parameters from bou.in file            !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine ReadInputFile
      use param
      implicit none
      character(len=4) :: dummy
      integer :: ios
 
      open(unit=15,file='bou.in',status='old')
        read(15,301) dummy
        read(15,*) nxm,nym,nzm,nsst,nwrit,nread
        read(15,301) dummy
        read(15,*) ntst,tout,tmax,ireset,walltimemax
        read(15,301) dummy
        read(15,*) xlen,ylen,istr,strr
        read(15,301) dummy
        read(15,*) zlen,istr3,str3
        read(15,301) dummy
        read(15,*) ren,pra,dt,resid,cflmax
        read(15,301) dummy
        read(15,*) tsta,starea
        read(15,301) dummy       
        read(15,*) idtv,dtmax,cfllim  
        read(15,301) dummy       
        read(15,*) imovie, tframe
        read(15,301) dummy       
        read(15,*) cou, v3in
        read(15,301) dummy       
        read(15,*) inslwn, inslws,vel3lw,vel3uw,vel1lw,vel1uw
        read(15,301) dummy
        read(15,*) infig, iray
        read(15,301) dummy
        read(15,*) stlfx
!       optional entries, each a header line and a value line:
!         TEMB                scalar value in the IBM body (default 0)
!         FCONV  IAGE  ISTAT  buoyancy factor (+fconv*dens in the vy
!                             equation), age of air on/off, 3D
!                             statistics on/off (defaults 0 0 0)
        temb = 0.0
        fconv = 0.0
        iage = 0
        istat = 0
        read(15,301,iostat=ios) dummy
        if(ios.eq.0) read(15,*,iostat=ios) temb
        if(ios.ne.0) temb = 0.0
        if(ios.eq.0) read(15,301,iostat=ios) dummy
        if(ios.eq.0) then
         read(15,*,iostat=ios) fconv, iage, istat
         if(ios.ne.0) then
          fconv = 0.0
          iage = 0
          istat = 0
         endif
        endif
301     format(a4)                
      close(15)

      call MpiBarrier

      pec = ren*pra   ! Peclet = Re*Pr (diffusivity = 1/(Re*Pr))
      pi=2.d0*dasin(1.d0)                          

      nx=nxm+1                                                          
      ny=nym+1                                                          
      nz=nzm+1
      nxmh=nxm/2+1

      if(imovie.eq.1) flagmov = .true.
      
      return
      end
