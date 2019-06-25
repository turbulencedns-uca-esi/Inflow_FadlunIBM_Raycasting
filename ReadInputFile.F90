      subroutine ReadInputFile
      use param
      implicit none
      character(len=4) :: dummy
 
      open(unit=15,file='bou.in',status='old')
        read(15,301) dummy
        read(15,*) n1m,n2m,n3m,nsst,nwrit,nread
        read(15,301) dummy
        read(15,*) ntst,tout,tmax,ireset,walltimemax
        read(15,301) dummy
        read(15,*) rext,rext2,istr,strr
        read(15,301) dummy
        read(15,*) alx3,istr3,str3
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
301     format(a4)                
      close(15)

      call MpiBarrier

      pec = ren/pra
      pi=2.d0*dasin(1.d0)                          

      n1=n1m+1                                                          
      n2=n2m+1                                                          
      n3=n3m+1
      n1mh=n1m/2+1

      if(imovie.eq.1) flagmov = .true.
      
      return
      end
