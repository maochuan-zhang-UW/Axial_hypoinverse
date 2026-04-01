      subroutine hybda 
c Data initialization
C Do with equals so that values are set every time MEX files are called

      include 'HYPCOM.'

c Forward modelling
      forward =.false.

c Constants
      pi = 3.14159 
      rdeg = 57.2958 

c Status variable
      istat =0

c Misc
      dmin=0.0
      maxgap=0

c Control parameters
c Integers  
      do i=1,30
        ictrl(i) =0
      end do
      ixyin=0
      ixyout=0
      iprctrl =0
      iprstat =0
      iprvel =0
      iprphase =0
      iprloc =0
      iprlast =0
      iprfor =0
      ijunk = 0 
      itrlim = 10 
      itrdis = 4 
      itrres = 4 
      idlytype =0
      minsta = 3 
      inomexerr = 0 
      minphs = 3 
      iwtno=0
      iwtyes=0
c Reals     
      do i=1,30
        rctrl(i) =0.0
      end do
      rlat0=0.0
      rlon0=0.0
      ztrdflt =3.0
      rderr = .05 
      swt = 0.333 
      pos = 1.7
      datum = 0.0 
      vstatic = 4.0 
      ercof = 1. 
      dquit = .01 
      drqt = .001 
      dxfix = 4. 
      dzmax = 5. 
      dzair = .5 
      damp = .9 
      eigtol = .01 
      rback = .02 
      bacfac = .6 
      discut = 50. 
      disw1 = 1. 
      disw2 = 3. 
      rmscut = .16 
      rmsw1 = 1. 
      rmsw2 = 3. 
      rnetmax = 100. 
      tnetmax = 20. 
      
      end
