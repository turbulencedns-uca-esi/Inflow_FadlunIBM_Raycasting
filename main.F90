      program papero
      use mpih
      use mpi_param
      use local_arrays, only: vy,vz,pr,vx,dens
      use param
      use hdf5
      use ibm_param
      implicit none
      integer :: n,ns,nt
      real :: ts,te
      integer :: ntstf, l, hdf_error, ntmp,i,m,errorcode
      real    :: cflm,dmax,minwtdt
      real    :: ti(2), tin(3)

      call InitializeMPI

      nt = 0
!$OMP  PARALLEL &
!$OMP  REDUCTION(+:nt)
      nt = nt + 1
!$OMP  END PARALLEL

      if (ismaster) then 
       write(6,*) 'MPI tasks=', numtasks
       write(6,*) 'OMP threads per task=', nt
       write(6,*) 'No. of processors=', nt*numtasks
      end if
      
      call ReadInputFile
      call MpiBarrier

      if(ismaster) call OpenLogs

      if(ismaster) then

      write(6,112)xlen/zlen, ylen/zlen
  112 format(//,20x,'I N F L O W ',//,10x, &
       '3D Cell with aspect-ratio:  X/Z = ',f5.2,' Y/Z = ',f5.2)
      write(6,142) 
  142 format(//,8x,'Periodic lateral wall boundary condition')
      write(6,202) ren
  202 format(/,5x,'Parameters: ',' Rey=',e10.3)
      if(idtv.eq.1) then
         write(6,204) cflmax
  204 format(/,5x,'Variable dt and fixed cfl= ',e11.4,/ )            
      else 
         write(6,205) dtmax,cfllim
  205 format(/,5x,'Fixed dt= ',e11.4,' and maximum cfl=',e11.4,/ ) 
      endif

      endif

      call InitTimeMarchScheme

      call mpi_workdistribution

      call InitArrays

      tin(1) = MPI_WTIME()
      
      call HdfStart

!      call initstst
      call CreateGrid
      call InitPressureSolver

      if(ismaster) then
      write(6,754)nx,ny,nz                                              
  754 format(/,5x,'grid resolution: ',' nx= ',i5,' ny= ',i5, &
       ' nz= ',i5/)                       
      write(6,755) 1.d0/dx1,1.d0/dx2,1.d0/dx3,dt,ntst                  
  755 format(/,2x,' dx1=',e10.3,' dx2=',e10.3,' dx3=',e10.3,' dt=' &
       ,e10.3,' ntst=',i7,/)
      endif

      
      time=0.d0


!     IBM Object is a simple analytic function

      if(iray.eq.-1) then 

         call DefineIBMObject

      else if(iray.eq.0) then

!      Read Raycasted data from ray.data

         if(ismaster) write(*,*) 'Read the Tag....'
         open(555,file='ray.data',form='unformatted')
         do i=1,4
            write(*,*)'Loop ',i
            read(555)npunifx(i),npunfx(i)
            do n=1,npunfx(i)
               do m=1,3
                  read(555)indgeo(i,n,m)
                  read(555)indgeoe(i,n,m)
                  read(555)distb(i,n)
               enddo
            enddo
            do n=1,npunifx(i)
               do m=1,3
                  read(555)indgeoee(i,n,m)
               enddo
            enddo
         enddo
         close(555)

        else 

!        Raycast from stl

         if (ismaster) write(*,*) 'Read geometry from ',stlfx

         call readgeo3ddim(nbfx,stlfx)
         call readgeo3d(mpugeo,xyzbfx,barfx,areafx,nbfx,stlfx)
         call readnormals(mpugeo,nxyzfx,nbfx,stlfx)

         nkix = 1
         nkfx = nz
         njix = 1
         njfx = ny
         niix = 1
         nifx = nx

        call ibgrid3d(0,nx,ny,nz,xc,yc,zz &
                       ,mpugeo,nbfx,xyzbfx,nxyzfx,barfx,areafx &
                       ,mpun,mpun,npunifx,npunfx,indgeoee &
                       ,indgeo,indgeoe,distb,0.0,0.0,0.0 &
                       ,vbfx,vbifx,ntribfx &
                       ,niix,nifx,njix,njfx,nkix,nkfx)

         npunt = npunfx(1)+npunifx(1)
         if(npunt.gt.mpun) then
          write(6,*) ' MPUN has insufficient dimension, NPUNT = ',npunt
         end if
         npunr = npunfx(2)+npunifx(2)
         if(npunr.gt.mpun) then
          write(6,*) ' MPUN has insufficient dimension, NPUNR = ',npunr
         end if
         npunz = npunfx(3)+npunifx(3)
         if(npunz.gt.mpun) then
          write(6,*) ' MPUN has insufficient dimension, NPUNZ = ',npunz
         end if
         write(6,*) ' NPUNT = ',npunfx(1),npunifx(1)
         write(6,*) ' NPUNR = ',npunfx(2),npunifx(2)
         write(6,*) ' NPUNZ = ',npunfx(3),npunifx(3)


         if(myid.eq.0) then
         open(555,file='ray.data',form='unformatted')
         do i=1,4
            write(555)npunifx(i),npunfx(i)
            do n=1,npunfx(i)
               do m=1,3
                  write(555)indgeo(i,n,m)
                  write(555)indgeoe(i,n,m)
                  write(555)distb(i,n)
               enddo
            enddo
            do n=1,npunifx(i)
               do m=1,3
                  write(555)indgeoee(i,n,m)
               enddo
            enddo
         enddo
         close(555)
        end if

      end if
 
      call mpi_clean_ibm

      vmax = 0.0

      if(nread.eq.0) then

       if(ismaster) write(6,*)' nread=0 ---> create initial conditions'
        
       call CreateInitialConditions
       call update_both_ghosts(nx,ny,pr,kstart,kend)
       call update_both_ghosts(nx,ny,vx,kstart,kend)
       call update_both_ghosts(nx,ny,vy,kstart,kend)
       call update_both_ghosts(nx,ny,vz,kstart,kend)
       call update_both_ghosts(nx,ny,dens,kstart,kend)

       ntime=0                                                         
       time=0.d0
       cflm=0.d0
  
      else
    
       if(ismaster) write(6,*)' nread=1 ---> read initial conditions '

       call ReadFlowField
       call update_both_ghosts(nx,ny,pr,kstart,kend)
       call update_both_ghosts(nx,ny,vx,kstart,kend)
       call update_both_ghosts(nx,ny,vy,kstart,kend)
       call update_both_ghosts(nx,ny,vz,kstart,kend)
       call update_both_ghosts(nx,ny,dens,kstart,kend)

       tmax = tmax + time

      endif

!     IBM: masks of the forced points for the implicit solves
      call SetupIBMMask

      call CheckDivergence(dmax)

      if(myid.eq.0) write(6,*)' initial divg dmax  ',dmax
   
      ntstf=ntst                                                   

      if(ismaster) write(6,711) ntstf,tout
711   format(3x,'check in cond :  ntstf =',i8,2x,'tout =',f10.1//)

!     If variable timestep 

      if(idtv.eq.1) then
            
       if(ismaster) write(6,*)ntime,time,vmax(1),vmax(2),vmax(3),dt,dmax

      else

       if(ismaster) then
        write(6,*)ntime,time,vmax(1),vmax(2),vmax(3),cflm,dmax
       endif

       cflm=cflm*dt

      endif

      if(ismaster) then
       tin(2) = MPI_WTIME()
       write(6,*) 'Initialization Time = ', tin(2) -tin(1), ' sec.'
      endif
                                                                        

!
!  ********* starts the time dependent calculation ***

      errorcode = 0 ! set errocode to 0 (OK)
      minwtdt = huge(0.0d0) ! initialize minimum time step walltime

      do ntime=0,ntstf                                           

       ti(1) = MPI_WTIME()

       call CalcMaxCFL(cflm)
            
!      Adjust timestep or exit if too small

       if(idtv.eq.1) then
         if(ntime.ne.1) then
            dt=cflmax/cflm
            if(dt.gt.dtmax) dt=dtmax
         endif
         if(dt.lt. 0.00000001d0) errorcode=166 
       else
         cflm=cflm*dt
         if(cflm.gt.cfllim) errorcode=165 
       endif

       call TimeMarcher

       time=time+dt

       if((ntime.eq.1).or.(mod(time,tout).lt.dt)) then 

         call CheckMaxVel
         if(maxval(vmax).gt.1000.d0) errorcode=266 !blowup (or NaN, see CheckMaxVel)

         call CalcMaxCFL(cflm) !Recalculate CFL 
         if(idtv.ne.1) cflm=cflm*dt 

         call CheckDivergence(dmax)
         if(dmax.gt.resid) errorcode=169 !If velocity field not solenoidal, stop

        end if

        if((mod(time,tframe).lt.dt).and.flagmov) call Dump3DFiles
          
        if(time.gt.tmax) errorcode=333 

        ti(2) = MPI_WTIME()
        minwtdt = min(minwtdt,ti(2) - ti(1))

        if((mod(time,tout).lt.dt).and.ismaster) then
          write(6,*) 'Iteration Time = ', ti(2) -ti(1), ' sec.'
        endif


        if( (ti(2) -tin(1)) .gt. walltimemax) errorcode=334

        if( ntime .eq. ntst ) errorcode = 555

        call MpiBcastInt(errorcode)

      if(errorcode.ne.0) then

!EP    dt too small
        if(errorcode.eq.166) call QuitRoutine(tin,.false.,errorcode)

!EP   cfl too high    
        if(errorcode.eq.165) call QuitRoutine(tin,.false.,errorcode)

!EP   velocities diverged
        if(errorcode.eq.266) call QuitRoutine(tin,.false.,errorcode)

!EP   mass not conserved
        if(errorcode.eq.169) call QuitRoutine(tin,.false.,errorcode)

!EP   Physical time exceeded tmax, no error; normal quit
        if(errorcode.eq.333) call QuitRoutine(tin,.true.,errorcode)

!EP   walltime exceeded walltimemax, no error; normal quit
        if(errorcode.eq.334) call QuitRoutine(tin,.true.,errorcode)

!RS   FFT input not correct
        if(errorcode.eq.444) call QuitRoutine(tin,.false.,errorcode)

!RS   maximum number of timesteps reached, no error; normal quit
        if(errorcode.eq.555) call QuitRoutine(tin,.true.,errorcode)

        errorcode = 100 !EP already finalized

        exit

      endif
 
      end do

      call QuitRoutine(tin,.true.,errorcode)

      stop                                                              
      end                                                               



