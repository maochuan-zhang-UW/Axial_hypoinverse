      subroutine hypoinput(nrhs,stat,mstat,nstat,velmod,mvelmod,nvelmod,
     *                   tobs,mtobs,ntobs,xyztr,nxyztr,control,ncontrol)
* Process matlab input variables

      real*8 stat(mstat,nstat)
      real*8 velmod(mvelmod,nvelmod)
      real*8 tobs(mtobs,ntobs)
      real*8 xyztr(nxyztr)
      real*8 control(ncontrol)
  
      character*5 sta
      character*1 char1
      logical new, newstat, pwave
      real*8 statlon,statlat,tobs1,tsec, dum
      integer*4 itime(9),epoch

      include 'HYPCOM.'

* Use variable CONTROL to set parameters
* Uses common block /CTRL/ and equivalence statements in HYPCOM.
      if ((imex.le.2).and.(nrhs.ge.5)) then
        do i=1,min(30,ncontrol)
          if (nint(control(i)).ne.nochange) then
            ictrl(i)=nint(control(i))
          end if
        end do
        do i=31,min(60,ncontrol)
          if (nint(control(i)).ne.nochange) then
            rctrl(i-30)=real(control(i))
          end if
        end do
      end if
      if (imex.eq.1) then
        iprfor=0
      elseif (imex.eq.2) then
        iprloc=0
        iprlast=0
      end if

* Print introductory blurb
* Print control variables (useful for debugging)
      if ((iprctrl.gt.0).or.(iprstat.gt.0).or.(iprvel.gt.0)
     *                  .or.(iprphase.gt.0).or.(iprloc.gt.0)) then
        call prctrl
      end if

* Get station information from STAT
* Origin of network and conversion factors (these conversion factors are 
* only used if the network coordinates are input in kilometers).
      if (stat(1,1).eq.0.0) then
        rlonref=stat(1,2)
        rlatref=stat(1,3)
      else
        rlonref=rlon0
        rlatref=rlat0
      end if
      rlat2km=abs(111132.92-559.82*cos(2*rlatref/rdeg)
     *       +1.175*cos(4*rlatref/rdeg)-0.0023*cos(6*rlatref/rdeg))/1000
      rlon2km=abs(111412.84*cos(rlatref/rdeg)-93.5*cos(3*rlatref/rdeg)
     *           +0.118*cos(5*rlatref/rdeg))/1000
      coslat=cos(rlatref/rdeg)
* Convert stations to x and y
      if (mstat.gt.maxsta) then
        write(string,*)'Number of stations = ',mstat,'\n'
        print*, string
        write(string,*)'Maximum allowed stations (MAXSTA) = ',maxsta,
     *                 '\n'
        print*, string
        istat=1
        return
      end if
      jsta=mstat
      do i=1,mstat
        if (ixyin.ne.1) then
          statlon=stat(i,2)
          statlat=stat(i,3)
        else
          statlon=stat(i,2)/rlon2km+rlonref
          statlat=stat(i,3)/rlat2km+rlatref
        end if
        write(stanam(i)(1:5),'(i5)')nint(stat(i,1))
        jlond(i)=int(statlon)
        jlonm(i)=nint((statlon-jlond(i))*600000)
        jlatd(i)=int(statlat)
        jlatm(i)=nint((statlat-jlatd(i))*600000)
        if (nstat.ge.4) then
          if (idlytype.eq.0) then
            jpd(1,i)=stat(i,4)*10000.
          else if (idlytype.eq.1) then
            jpd(1,i)=(datum-stat(i,4))/vstatic*10000.
          end if
        else
          jpd(1,i)=0.0
        end if
        if (nstat.ge.5) then
          if (idlytype.eq.0) then
            jsd(1,i)=stat(i,5)*10000.
          else if (idlytype.eq.1) then
            jsd(1,i)=(datum-stat(i,5))/(vstatic/pos)*10000.
          end if
        else
          jsd(1,i)=jpd(1,i)*pos
        end if
      end do
      if (iprstat.gt.0) then
        call prstat
      end if
* Mean station position
      rlonmn=0.0d0
      rlatmn=0.0d0
      do i=1,mstat
        rlonmn=rlonmn+stat(i,2)
        rlatmn=rlatmn+stat(i,3)
      end do
      rlonmn=rlonmn/mstat
      rlatmn=rlatmn/mstat
* Redo conversion factors if no x/y input/output is required
      if ((ixyin.ne.1).and.(ixyout.ne.1)) then
        rlonref=rlonmn
        rlatref=rlatmn
        rlat2km=abs(111132.92-559.82*cos(2*rlatmn/rdeg)
     *       +1.175*cos(4*rlatmn/rdeg)-0.0023*cos(6*rlatmn/rdeg))/1000
        rlon2km=abs(111412.84*cos(rlatmn/rdeg)-93.5*cos(3*rlatmn/rdeg)
     *           +0.118*cos(5*rlatmn/rdeg))/1000
        coslat=cos(rlatref/rdeg)
*        print*,'rlat2km',rlat2km
*        print*,'rlon2km',rlon2km
*        print*,'rlatref',rlatref
*        print*,'rlonref',rlonref
      end if
* Check station data to make sure stations are not too far apart
      do i=1,mstat
        rdis=sqrt(real(
     *   ((rlonmn-stat(i,2))*coslat)**2+(rlatmn-stat(i,3))**2 ))
        rdis=rdis*111.19
        if (rdis.gt.rnetmax) then
          write(string,*)'Station = ',stanam(i),'\n'
          print*, string
          write(string,*)'Distance from mean station location = ',
     *                   rdis,'\n'
          print*, string
          write(string,*)'Maximum distance allowed (RNETMAX) = ',i
     *                   rnetmax,'\n'
          print*, string
          istat=2
          return
        end if
      end do
        
* Get velocity model from VELMOD
      nvmod = nvelmod - 1;
      if (mvelmod.gt.nlyr) then
        write(string,*)'Velocity model layers = ',mvelmod,'\n'
        print*, string
        write(string,*)'Maximum allowed layers (NLYR) = ',nlyr,'\n'
        print*, string
        istat=11
        return
      end if
      do imod=1,nvmod
c       Loop through to eliminate boundaries where he velocity does not change
        j = 1
        do i=1,mvelmod
          if (i.eq.1) then
            d(1,imod)=velmod(i,1)
            vel(1,imod)=velmod(i,imod+1)
          elseif (i.gt.1) then
            if (velmod(i,imod+1).ne.vel(i-1,imod+1)) then
              j = j + 1;
              d(j,imod)=velmod(i,1)
              vel(j,imod)=velmod(i,imod+1)
            end if
          end if
        end do
        lay(imod) = j
        do i=1,lay(imod)
          vsq(i,imod)=vel(i,imod)*vel(i,imod)
          if (i.gt.1) then
            thk(i-1,imod)=d(i,imod)-d(i-1,imod)
          else
            thk(lay(imod),1)=999.
          end if
        end do
      end do
      if (iprvel.gt.0) then
        call prvel
      end if
      do imod=1,nvmod
        do i=1,lay(imod)-1
          if (thk(i,imod).le.0) then
            write(string,*)'Model = ',imod,';  Layer = ',i+1,'\n'
            print*, string
            istat=12
            return
          end if
          if (vel(i+1,imod).lt.vel(i,imod)) then
            write(string,*)'Model = ',imod,';  Layer = ',i+1,'\n'
            print*, string
            istat=13
            return
          end if 
        end do
      end do

* Get phase data from TOBS 
* In Hypoinverse P and S waves for the same station are kept together
* However, since I input only one phase at a time no attempt is made
* to associate P and S waves for the same station
* kstamat does track the total number of separate stations
      if (mtobs.lt.minphs) then
        write(string,*)'Number of arrival times = ',mtobs,'\n'
        print*, string
        write(string,*)'Minimum allowed times (MINPHS) = ',
     *                 minphs,'\n'
        print*, string
        istat=21
        return
      end if
      if ((mtobs.gt.maxphs).and.(mtobs.gt.mmax)) then
        write(string,*)'Number of arrival times = ',mtobs,'\n'
        print*, string
        write(string,*)'Maximum allowed times (MAXPHS & MMAX) = ',
     *                 min(maxphs,mmax),'\n'
        print*, string
        istat=22
        return
      end if
      if (iprphase.gt.0) then
        write(string,9000)
        print*, string
 9000   format('OBSERVED PHASE DATA\n',
     *  '  STAT  P/S      CALENDER TIME       WEIGHT  ',
     *  '  REL T       DBLE TIME\n') 
      end if
      ksta=mtobs
      iok=0
      tmean=0.0d0
      if (ntobs.ge.3) then
        do i=1,ksta
          tmean=tmean+tobs(i,3)
        end do
      end if
      tmean=tmean/ksta
      kstamat=0
      ms=0
      mp=0

      do i=1,ksta
        if (ntobs.ge.3) then
          tobs1=tobs(i,3) 
        else
          tobs1=0.0d0
        end if
        iok=iok+1
        write(sta,'(i5)')nint(tobs(i,1))
        kindx(i)=0
        do j=1,jsta  
          if (sta.eq.stanam(j)) kindx(iok)=j
        end do

        if (kindx(iok).eq.0) then
          write(string,*)'Unknown station in phase data = ',sta,'\n'
          print*, string
          istat=23
          return
        end if
        if (ntobs.gt.3) then
          if (abs(tobs1-tmean).gt.tnetmax) then
            write(string,*)'Arrival = ',i,'\n'
            print*, string
            write(string,*)'Time offset from mean time = ',
     *                    tobs1-tmean,'\n'
            print*, string
            write(string,*)'Maximum time offset allowed (RNETMAX) = ',
     *                    tnetmax,'\n'
            print*, string
            istat=24
            return
          end if
        end if
        new=.true.
        do j=1,i-1
          if (kindx(i).eq.kindx(j))new=.false.
        end do
        if (new)kstamat=kstamat+1
        if (iok.eq.1) then
          call epoch2moda(tobs1,kyear,kmonth,kday,khour,kmin,dum)
          call moda2epoch(kyear,kmonth,kday,khour,kmin,0.0,tref)
          kyear = kyear - 1900
          if (kyear.gt.99) kyear=kyear-100
        end if 
        call epoch2moda(tobs1,lyear,lmonth,lday,lhour,lmin,sec)
        lyear = lyear - 1900
        if (lyear.gt.99) lyear=lyear-100;
        kpswt(iok)=' '
        kprk(iok)=' '
        kp(iok)=0
        lpwt=100
        ksrk(iok)=' '
        ks(iok)=0
        lswt=100
* For a single velocity model, STAT(:,2) is a logical denoting P (0) or S (1)
* For multiple velocity models, STAT(:,2) denotes which model and the
* even numbered models are assumed to be S-wave models
        if (nvmod.eq.1) then
          kmod(iok) = 1
          if (nint(tobs(i,2)).eq.0) then
            pwave = .true.
          else if (nint(tobs(i,2)).eq.1) then
            pwave = .false.
          else
            write(string,*)'TOBS(:,2) should be 0 or 1 for',
     *        ' the single velocity model option ',tobs(i,2),'\n'
            print*, string
            istat=25 
            return
          end if
        else
          kmod(iok) = nint(tobs(i,2))
          if (mod(kmod(iok),2).eq.1) then
            pwave = .true.
          else
            pwave = .false.
          end if
          if ((kmod(iok).lt.1).or.(kmod(iok).gt.nvmod)) then
            write(string,*)'TOBS(:,2) should be an integer between',
     *             ' 1 and ',nvmod,' for the multiple',
     *             ' velocity model option ',tobs(i,2),'\n'
            print*, string
 9876       format('iok = ', i3,'  Tobs(*,2)',f6.2,'  kmod=',i8,'\n')
            write(string,9876)i, tobs(i,2), kmod(iok)
            print*, string
             istat=26 
             return
          end if
        end if   
        if (pwave) then
          mp=mp+1
          kp(iok)=nint((tobs1-tref)*10000)
          kprk(iok)='P'
          char1='P'
          if (ntobs.ge.4) then
            wt=tobs(i,4)
          else
            wt=1.0
          end if
          lpwt=nint((1.0-wt)*100)
          lpwt=max(lpwt,0)
          lpwt=min(lpwt,100)
*        else if (nint(tobs(i,2)).eq.1) then
        else 
          ms=ms+1
          ks(iok)=nint((tobs1-tref)*10000)
          ksrk(iok)='S'
          char1='S'
          if (ntobs.ge.4) then
            wt=tobs(i,4)
          else
            wt=1.0
          end if
          lswt=nint((1.0-wt)*100)
          lswt=max(lswt,0)
          lswt=min(lswt,100)
*         if (nvmod.eq.1) then
*          kmod(iok) = 1
*         end
        end if
        kwt(iok)=1000*lswt+lpwt
        if (iprphase.gt.0) then
          write(string,9001)sta,char1,lyear,lmonth,lday,lhour,
     *                   lmin,sec,min(lpwt,lswt),wt,
     *                   real(tobs1-tmean),tobs1
          print*, string
9001      format(a5,4x,a1,4x,i2,'/',i2,'/',i2,1x,i2,':',i2,f6.2,
     *             2x,i2,f6.2,1x,f7.2,d20.10,'\n')
        end if
      end do 
      if (iprphase.gt.0) then
        string='\n\n'
        print*, string
      end if
      if (kstamat.lt.minsta) then
        write(string,*)'Number of stations with arrivals = ',
     *                  kstamat,'\n'
        print*, string
        write(string,*)
     *      'Minimum number of stations required (MINSTA) = ',
     *       minsta,'\n'
        print*, string
        istat = 3
        return
      end if

* Trial location from arrival time data and XYZTR
* First find nearest station
      inear=1
      ktemp=kp(1)
      do i=2,ksta
        lpwt=mod(kwt(i),1000)
        if ((lpwt.ne.100).and.(kp(i).lt.ktemp)
     *                   .and.(kprk(i).ne.' ')) then 
          ktemp=kp(i)
          inear=i
        end if
      end do
c Line added on Aug 24, 2005
      inear1 = inear
      inear=kindx(inear)
      clat=jlatd(inear)+real(jlatm(inear))/600000.
      clon=jlond(inear)+real(jlonm(inear))/600000.
      if (ntobs.ge.3) then
c Line modified to replace inear with inear1 on Aug 24, 2005
        t1=tobs(inear1,3)-tref
      else
        t1=0.0-tref
      end if
* then deal with XYZTR
      if (nrhs.lt.4) then
        ztr=ztrdflt
      else 
        if (nxyztr.eq.3) then
          if (ixyin.ne.1) then
            clon=xyztr(1)
            clat=xyztr(2)
          else
            clon=xyztr(1)/rlon2km+rlonref
            clat=xyztr(2)/rlat2km+rlatref
          end if
          ztr=xyztr(3)
        elseif (nxyztr.eq.2) then
          if (ixyin.ne.1) then
            clon=xyztr(1)
            clat=xyztr(2)
          else
            clon=xyztr(1)/rlon2km+rlonref
            clat=xyztr(2)/rlat2km+rlatref
          end if
          ztr=ztrdflt
        else if (nxyztr.ge.1) then
          ztr=xyztr(1)
        else
          ztr=ztrdflt
        end if
      end if

      return
      end
