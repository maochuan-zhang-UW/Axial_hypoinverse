      program hypoinv_unix

      integer nlhs, nrhs, mxIsNumeric 
      integer m1, n1, m2, n2, m3, n3, m4, n4, m5, n5, mo, no
      integer mxGetM, mxGetN

      include 'HYPCOM.'
      parameter(lenloc=19)
      
      real*8  stat(maxsta*5),velmod(nlyr*(lh+1))
      real*8  xyztr(3),tobs(8*maxsta),control(60)
      real*8  loc(19),tpred(16*maxsta),err3(9),err4(20)
      real*8  statout(4*maxsta)
      real*8  dim(11)
      integer*4 idim(11)

      pdebug = .true.

* Read in number of input arguments and their dimensions
      open (unit = 21, file = ".hypoinv_dimensions")
      read (21,*) dim(1)
      nrhs = dim(1)
      idim(1) = dim(1)
      do i = 1,2*nrhs
        read(21,*) dim(i+1)
        idim(i+1) = dim(i+1)
      end do
      close(21)
      print*, ''
      if (pdebug) then
        print*, 'Dimensions'
        do i = 1,2*nrhs+1
          print*,dim(i)
        end do  
      end if

* STAT - check dimensions and read in data
      m1 = idim(2)
      n1 = idim(3)
      if (((n1.lt.3).or.(n1.gt.5)).and.(istat.eq.0)) then
        print*, 'hypoinv: STAT must have 3-5 columns\n'
        istat = 108
      end if
      if ((m1.lt.minsta).and.(istat.eq.0)) then
        print*, 'hypoinv: STAT must have >= MINSTA rows\n'
        istat = 109
        end if
      open (unit = 21, file = ".hypoinv_stat")
      do i = 1,m1*n1
        read(21,*) stat(i)
      end do
      close(21)
      if (pdebug) then
        print*, ''
        print*, 'STAT'
        do i = 1,m1*n1
          print*,stat(i)
        end do
      end if

c VELMOD - check dimensions and read in data
      m2 = idim(4)
      n2 = idim(5)
      if (((n2.lt.2).or.(n2.gt.(lh+1))).and.(istat.eq.0)) then
         print*, 'hypoinv: VELMOD needs 2 to LH+1 columns\n'
         istat = 110
      end if
      if ((n2.gt.2).and.(mod(n2,2).ne.1).and.(istat.eq.0)) then
         print*, 'hypoinv: VELMOD must 2,3,5,7 ... columns\n'
        istat = 111
      end if
      if ((m2.eq.0).and.(istat.eq.0)) then
         print*, 'hypoinv: VELMOD must have at least 1 row\n'
        istat = 112
      end if
      open (unit = 21, file = ".hypoinv_velmod")
      do i = 1,m2*n2
        read(21,*) velmod(i)
      end do
      close(21)
      if (pdebug) then
        print*, ''
        print*, 'VELMOD'
        do i = 1,m2*n2
          print*,velmod(i)
        end do
      end if
 
c TOBS - check dimensions and read in data
      m3 = idim(6)
      n3 = idim(7)
      if (((n3.lt.3).or.(n3.gt.4)).and.(istat.eq.0)) then
          print*, 'hypoinv: TOBS must have 3-4 columns\n'
          istat = 113
        end if
        if ((m3.lt.minphs).and.(istat.eq.0)) then
          print*, 'hypoinv: TOBS must have >= MINPHS rows\n'
          istat = 116
        end if
      open (unit = 21, file = ".hypoinv_tobs")
      do i = 1,m3*n3
        read(21,*) tobs(i)
      end do
      close(21)
      if (pdebug) then
        print*, ''
        print*, 'TOBS'
        do i = 1,m3*n3
          print*,tobs(i)
        end do
      end if

c  XYZTR - Check dimensions and get data
      if (nrhs.ge.4) then
        m4=idim(8)
        n4=idim(9)
        if ((m4*n4.ne.0).and.(m4*n4.ne.1).and.
     *      (m4*n4.ne.3).and.(istat.eq.0)) then
          print*,'hypoinv: XYZTR must have 0,1 or 3 elements\n'
          istat = 114
        end if
        open (unit = 21, file = ".hypoinv_xyztr")
        do i = 1,m4*n4
          read(21,*) xyztr(i)
        end do
        close(21)
        if (pdebug) then
          print*, ''
          print*, 'XYZTR'
          do i = 1,m4*n4
            print*,xyztr(i)
          end do
        end if
      end if

c  CONTROL - Control parameters
      if ((nrhs.ge.5).and.(istat.eq.0)) then
        m5=idim(10)
        n5=idim(11)
        if (m5*n5.gt.60) then
          print*, 'hypoinv: CONTROL must have <=60 elements\n'
          istat = 115
        end if
        open (unit = 21, file = ".hypoinv_control")
        do i = 1,m5*n5
          read(21,*) control(i)
        end do
        close(21)
        if (pdebug) then
          print*, ''
          print*, 'CONTROL'
          do i = 1,m5*n5
            print*,xyztr(i)
          end do
        end if
      end if

      call hypoinv(nrhs,stat,m1,n1,velmod,m2,n2,
     *             tobs,m3,n3,xyztr,m4*n4,
     *             control,m5*n5,
     *             5,loc,tpred,
     *             err3,err4,statout)

c check istat for errors
      if (inomexerr.ge.1) then
        if (istat.eq.1) then
          print*, 'Too many stations\n'
        else if (istat.eq.2) then
          print*, 'Stations too far apart\n'
        elseif (istat.eq.3) then
          print*, 'Too few stations reporting arrivals\n'
        elseif (istat.eq.11) then
          print*, 'Too many velocity layers\n'
        elseif (istat.eq.12) then
          print*, 'Velocity model has a -ve layer thickness\n'
        else if (istat.eq.13) then
          print*, 'Velocity model has a low velocity zone\n'
        else if (istat.eq.21) then
          print*, 'Not enough travel times\n'
        else if (istat.eq.22) then
          print*, 'Too many travel time observations\n'
        else if (istat.eq.23) then
          print*, 'Unknown station in arrival time data\n'
        else if (istat.eq.24) then
          print*, 'Arrival times too far apart\n'
        else if (istat.eq.25) then
          print*, 'Single velocity model: Invalid PORS entry\n'
        else if (istat.eq.26) then
          print*, 'Multiple velocity models: Invalid PORS\n'
        else if (istat.eq.41) then
          print*, 'HYLOC : Adjustment too big\n'
        else if (istat.eq.42) then
          print*, 'HYLOC : Too many arrival times\n'
        else if (istat.eq.43) then
          print*, 'HYLOC : Convergence problems\n'
        end if
       end if

      
c Write output variables
       open (unit = 21, file = ".hypoinv_loc")
       do i = 1,19
         write(21,*) loc(i)
       end do 
       close(21)

       if (loc(1).eq.0) then
         open (unit = 21, file = ".hypoinv_tpred")
         do i = 1,m3*8
           write(21,*) tpred(i)
         end do 
         close(21)
         open (unit = 21, file = ".hypoinv_err3")
         do i = 1,9
           write(21,*) err3(i)
         end do 
         close(21)
         open (unit = 21, file = ".hypoinv_err4")
         do i = 1,20
           write(21,*) err4(i)
         end do 
         close(21)
         open (unit = 21, file = ".hypoinv_statout")
         do i = 1,m1*n1
           write(21,*) statout(i)
         end do 
         close(21)
       end if

      end program

c----------------------------------------------------
      subroutine hypoinv(nrhs,stat,mstat,nstat,velmod,mvelmod,nvelmod,
     *                   tobs,mtobs,ntobs,xyztr,nxyztr,control,ncontrol,
     *                   nlhs,loc,tpred,err3,err4,statout)

      parameter(lenloc=19)

      real*8 stat(mstat,nstat)
      real*8 velmod(mvelmod,nvelmod)
      real*8 tobs(mtobs,ntobs)
      real*8 xyztr(nxyztr)
      real*8 control(ncontrol)
* Note: Since dimensions of output variables are not passed explicitly
* be sure to check NLHS before modifying the following
      real*8 loc(lenloc)
      real*8 tpred(mtobs,8)
      real*8 err3(3,3)
      real*8 err4(5,4)
      real*8 statout(mstat,nstat)
      real*8 temporary
      logical minute
  
      include 'HYPCOM.'

* Printing location identifiers during debuging
      pdebug = .false.
      if (istat.ne.0) then
         loc(1)=istat
         return
      end if

* Set outputs to zero
      do i=1,lenloc
        loc(i) = 0.0d0
      end do
      do j = 1,8
        do i = 1,mtobs
          tpred(i,j) = 0.0d0
        end do
      end do
      do j = 1,3
        do i = 1,3
          err3(i,j) = 0.0d0
        end do
      end do
      do j = 1,4
        do i = 1,5
          err4(i,j) = 0.0d0
        end do
      end do
      do j = 1,nstat
        do i = 1,mstat
          statout(i,j) = 0.0d0
        end do
      end do

      if (istat.ne.0) then
         loc(1)=istat
         return
      end if
      
* Initialize block data
      call hybda
      if (pdebug) then
        print*, 'hypoinv 1.0\n'
      end if

* Process inputs
      imex=1
      call hypoinput(nrhs,stat,mstat,nstat,velmod,mvelmod,nvelmod,
     *               tobs,mtobs,ntobs,xyztr,nxyztr,control,ncontrol)
      if (istat.ne.0) then
        loc(1)=istat
        return
      end if

* Locate the event
      if (iwtno.eq.1) then
        itrdis=itrlim+1
        itrres=itrlim+1
      end if
      if (iprloc.ge.5) then
        print*, 'About to call hyloc\n'
      end if
      if (pdebug) then
        print*, 'hypoinv 2.0\n'
      end if
      call hyloc
      if (pdebug) then
        print*, 'hypoinv 3.0\n'
      end if
      if (iprloc.ge.5) then
        print*, 'Just called hyloc\n'
      end if
*     if ((iprloc.gt.0).and.(istat.eq.0)) then
*       call hylst
*     end if

      if (istat.ne.0) then
        loc(1)=istat
        return
      end if

* Assign output
      loc(1)=istat
      loc(2)=tref+t1
*      print*,'tref t1',tref,t1
* Really inelegant way of getting correct origin time for events where origin
* time iterates across the minute boundary
      minute = .true.
      do while (minute)
        minute = .false.
        do i=1,ksta
          temporary=tobs(i,3)-r(i)
          if (temporary.lt.loc(2)) then
*            print*,'i',i,loc(2)-temporary
            minute = .true.
          end if
        end do
        if (minute) then
          loc(2)=loc(2)-60;
*          print*,'hi'
        end if
      end do
      loc(3)=clon
      loc(4)=clat
      if (ixyout.eq.1) then
        loc(3)=(loc(3)-rlonref)*rlon2km
        loc(4)=(loc(4)-rlatref)*rlat2km
      end if
      loc(5)=z1
      loc(6)=erh
      loc(7)=erz
      loc(8)=nwr
      loc(9)=rms
      loc(10)=min(itr,itrlim)
      loc(11)=dmin
      loc(12)=maxgap
      loc(13)=rmswt
      loc(14)=kstamat
      loc(15)=m
      loc(16)=mp
      loc(17)=nwr-nws
      loc(18)=ms
      loc(19)=nws
      

      if (nlhs.ge.2) then
        do i=1,ksta
          tpred(i,1)=tobs(i,1)
          tpred(i,2)=tobs(i,2) 
          tpred(i,3)=tobs(i,3)-r(i)
          tpred(i,4)=w(i)
          tpred(i,5)=r(i)
          tpred(i,6)=dble(int(kazem(i)/180))
          tpred(i,7)=dble(iabs(kazem(i)-180*int(tpred(i,6))))
          tpred(i,8)=dble(import(i))/1000.0
        end do 
      end if
      
* I may want to swap lat + long around in the eigenvectors
      if (nlhs.ge.3) then
        do i=1,3
          err3(1,i)=serr(i)
          err3(2,i)=iaz(i)
          err3(3,i)=idip(i)
        end do
      end if
      if (nlhs.ge.4) then
        do i=1,4
          err4(1,i)=eigval(i)
          do j=1,4
            err4(j+1,i)=v(j,i)
          end do
        end do
      end if
* STATOUT = STAT except station locations are in units of output
      if (nlhs.ge.5) then
        do j=1,nstat
          do i=1,mstat
            statout(i,j)=stat(i,j)
          end do
        end do
        if ((ixyout.eq.1).and.(ixyin.ne.1)) then
          do i=1,mstat
            statout(i,2)=(statout(i,2)-rlonref)*rlon2km
            statout(i,3)=(statout(i,3)-rlatref)*rlat2km
          end do
        end if
        if ((ixyout.ne.1).and.(ixyin.eq.1)) then
          do i=1,mstat
            statout(i,2)=statout(i,2)/rlon2km+rlonref
            statout(i,3)=statout(i,3)/rlat2km+rlatref
          end do
        end if
      end if

      return
      end


