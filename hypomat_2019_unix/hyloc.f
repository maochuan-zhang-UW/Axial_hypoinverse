      subroutine hyloc
* A Messy routine - I have made the minimum number of adjustments
* If FORWARD=.true. then solves the forward problem
c--LOCATES ONE EARTHQUAKE FOR THE PROGRAM HYPOINVERSE
      logical conerr, lzfix, zfix, lfreew, quit
c--THIS IS THE HYPOCENTER ADJUSTMENT VECTOR
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
      dimension y(4)
* Common block for derivates for mex
      common /dermex/ der4mex(100,4)

c--INITIALIZE VARIABLES
      data nres / 2 /

* Initialize variables to avoid compile time warnings
      k2 = 0
      k1 = 0
      jbac =0

      if (pdebug) then
        print*, 'hypoinv 2.1\n'
      end if

      if ((iprloc.ge.1).or.(iprfor.ge.1)) then
        write(string,9000)
 9000   format('\nEVENT LOCATION\n')
        print*, string        
      end if
      n = 3
      if (forward) n=4
      nlast = n
      itr = 0
      lfreew = .true.
      done = .false.
      quit = .false.
      rmswtmin = 10000.
      oldrmswt = 10000.
      rr = 10000.
c--ZFIX INDICATES WHETHER DEPTH IS FIXED PERMANENTLY, & LZFIX INDICATES
c  WHETHER IT IS FIXED ON THIS ITERATION.
      z1 = ztr
      zfix = z1 .lt. 0.
      lzfix = .true.
      if (forward) lzfix=.false.
c--ZERO THE DATA NOT CALCULATED EACH ITERATION IF WE ARE PRINTING
c  A STATION LIST EACH ITERATION.
      z1 = abs(z1)
      if ((iprloc .ge. 4).or.(iprfor.ge.1)) then
      do 10 i = 1, m
   10 import(i) = 0
c******************* BEGIN ITERATION LOOP ******************************
c**
      end if
   30 m = 0
      nwr = 0
      d1 = 10000.
      d2 = 10000.
      itr = itr + 1
      if ((iprloc.ge.2).or.(iprfor.ge.2)) then
        write(string,9001)itr-imex+1
 9001   format('\n  ',78('-'),'\n\n  ITERATION = ',i2,'\n\n')
        print*, string        
      end if
* INFINTIE @@@ START
c--SIGNAL THE BEGINNING OF RESIDUAL & DISTANCE WEIGHTING
* Better distance conversions - Now defined in hypoinput
*      rlat2km=abs(111132.92-559.82*cos(2*clat/rdeg)
*     *           +1.175*cos(4*clat/rdeg)-0.0023*cos(6*clat/rdeg))/1000
*      rlon2km=abs(111412.84*cos(clat/rdeg)-93.5*cos(3*clat/rdeg)
*     *           +0.118*cos(5*clat/rdeg))/1000
*      coslat = cos(clat / rdeg)
      if (((itr .eq. itrdis).or.((itr.eq.1).and.(itrdis.eq.0))) 
     *                  .and. ((iprloc.ge.2).or.(iprfor.ge.1))) then
        write(string, fmt=1001)
        print*, string        
      end if
 1001 format('  BEGIN DISTANCE WEIGHTING\n')
      if (((itr .eq. itrres).or.((itr.eq.1).and.(itrres.eq.0))) 
     *                  .and. ((iprloc.ge.2).or.(iprfor.ge.1))) then
        write(string, fmt=1002) 
        print*, string        
      end if
 1002 format('  BEGIN RESIDUAL WEIGHTING\n')
      if (pdebug) then
        print*, 'hypoinv 2.2\n'        
      end if

   35 do 40 k = 1, ksta
c--DIST AND AZIMUTH FORMULAS ARE APPROXIMATE.
c--DISTANCE ERROR IS LESS THAN 3.E-10*D**3 FOR D IN KM AND LATS BETWEEN 
c+/- 70
c--THIS GIVES A 1 KM ERROR AT 700 KM.
c--TEMP=LAT DIFFERENCE, TEMP2=LON DIFFERENCE TIMES COS OF LAT
      j = kindx(k)

*      temp = (jlatd(j) + (jlatm(j) / 6000.)) - clat
c--CALCULATE AZIMUTH TO STATION IN DEG BETWEEN +/- 180
*      temp2 = ((jlond(j) + (jlonm(j) / 6000.)) - clon) * coslat
* Now temp and temp2 are in km
      temp = (jlatd(j) + (jlatm(j) / 600000.)) - clat
      temp=temp*rlat2km
      temp2 = (jlond(j) + (jlonm(j) / 600000.)) - clon
      temp2=temp2*rlon2km

      ktemp = 0
      if ((temp * temp2) .ne. 0.) ktemp = rdeg * atan2(- temp2,temp)
c--DISTANCE IN .05 KM
      kazem(k) = 180 * ktemp
c--AVOID INTEGER OVERFLOW & PROGRAM EXPLOSION WHEN DIST IS TOO LARGE
*      deltkm = 111.195 * sqrt((temp ** 2) + (temp2 ** 2))
      deltkm=sqrt((temp ** 2) + (temp2 ** 2))
      if (deltkm .gt. 1600.) then
        istat=41
      if ((iprloc.ge.2).or.(iprfor.ge.1)) then
        write(string,1007) kyear,kmonth,kday,khour,kmin, itr, stanam(j)
        print*, string        
      end if
 1007 format('  ABORT EVENT ',5i3,' IN ITR = ',i2,'\n',
     *      '  BECAUSE DIST TO ',a5,' EXCEEDS 1600 KM\n',
     *      '  OUTPUT DATA WILL NOT BE SELF-CONSISTENT\n')
      quit = .true.
      done = .true.
      deltkm = 1600.
      end if
c--DETERMINE THE INDEX OF THE 2ND CLOSEST STATION
      kdis(k) = (2000. * deltkm) + .5
      if (deltkm .lt. d1) then
      d2 = d1
      k2 = k1
      d1 = deltkm
      k1 = k
      goto 40
      end if
      if (deltkm .lt. d2) then
      d2 = deltkm
      k2 = k
      end if
c--TEMP3 IS THE DISTANCE WEIGHTING SCALE FACTOR
   40 continue
      if (pdebug) then
        print*, 'hypoinv 2.2\n'      
      end if
      temp3 = kdis(k2) * .0005
      if (temp3 .lt. discut) temp3 = discut
      temp = temp3 * disw1
c++++++ LOOP OVER REPORTING STATIONS TO CALC DIST WTS & LOG IN TIMES +++
c+++
      temp2 = temp3 * disw2
      do 50 k = 1, ksta
      j = kindx(k)
c-- APPLY DISTANCE AND STATION WEIGHTS
      deltkm = kdis(k) * .0005
      wfac = 1.0
      if (((deltkm .ge. temp) .and. (itr .ge. itrdis)) .and. lfreew) 
     &then
      if (deltkm .gt. temp2) then
      wfac = 0.
      else
      wfac = ((.5 * cos((pi * (deltkm - temp)) / (temp2 - temp))) + .5)
     & * wfac
      end if
c--DECODE P & S WEIGHTS
      end if
      lswt = kwt(k) / 1000
      lpwt = kwt(k) - (1000 * lswt)
c--LOG IN P ARRIVAL TIMES AND WEIGHTS
      if (kprk(k).ne.' ') then
      m = m + 1
      if (m .gt. mmax) goto 52
      w(m) = 0.
      if ((lpwt.lt.100).and.(kprk(k).ne. '  ')
     *                 .and.(kpswt(k).eq.' ')) then
        w(m) = (.01 * wfac) * (100 - lpwt)
        winput(m)=w(m)
      end if
      if (w(m) .gt. 0.) nwr = nwr + 1
      ind(m) = k
      end if
c--LOG IN S ARRIVAL TIMES AND WEIGHTS
      if (ksrk(k) .ne. '  ') then
      m = m + 1
      if (m .gt. mmax) goto 52
      w(m) = 0.
      if ((lswt .lt. 100) .and. (kpswt(k) .eq. ' ')) then
        w(m) = ((.01 * wfac) * (100 - lswt)) * swt
        winput(m)=w(m)
      end if
c--USE IND BOTH TO INDEX ARRIVALS TO PHASE CARDS AND FLAG S ARRIVALS
      if (w(m) .gt. 0.) nwr = nwr + 1
      ind(m) = k + 10000
c--END OF STATION LOOP
      end if
   50 continue
      if (pdebug) then
        print*, 'hypoinv 2.4\n'
      end if

      if (quit) goto 510
c--COME HERE IN CASE OF TOO MANY PHASES
      goto 54
   52 m = mmax
      k = ind(m)
      j = kindx(k)
      if (((iprloc.ge.1).or.(iprfor.ge.1)) .and. (itr .eq. 1)) then
        write(string, fmt=1004) stanam(j)
        print*, string
        istat=42
      end if
 1004 format('TOO MANY PHASES. LAST STATION INCLUDED IS ',a,'\n')
c++++++++++++++ CALC ALL TRAVEL TIMES AND DERIVS ++++++++++++++++++++
c--PASS TRAVEL TIMES & DERIVATIVES IN COLS OF ARRAY A:
c  A(I,1)  AIN   ANGLE OF INCIDENCE
c  A(I,2)  T     TRAVEL TIME
c  A(I,3)  DTDR  TT DERIV WRT DISTANCE
c  A(I,4)  DTDZ  TT DERIV WRT DEPTH
cC--USE MODTYP(MOD) TO DETERMINE WHICH ROUTINE TO CALL
cC  USE THE SAME MODEL FOR ALL STATIONS
c	IF (MODTYP(MOD).EQ.0) THEN
c	  CALL HYTRT
c	ELSE
c	  CALL HYTRH
c	END IF
c--GET ALL TRAVEL TIMES & DERIVATIVES, INCLUDING MULTIPLE MODELS
   54 if (m .lt. minphs) goto 500
c--LOOP OVER ALL ARRIVAL TIMES TO CALC EMERGENCE ANGLES, RESIDUALS, ETC.
* Remove call to hytra (Following 4 lines are all we need)
      if (pdebug) then
        print*, 'hypoinv 2.5\n'
      end if
      call hytrh
      if (pdebug) then
        print*, 'hypoinv 2.6\n'
      end if
c--FIND STATION INDEX AND REMOVE KPS AS AN S FLAG
      do 60 im = 1, m
      k = ind(im)
      kps = k / 10000
      k = k - (10000 * kps)
c--RECORD EMERGENCE ANGLE AND AZIMUTH
c--MAKE THEM THE SAME SIGN TO FIT BOTH IN A 16-BIT WORD
      j = kindx(k)
      ktemp = kazem(k) / 180
      azm = ktemp / rdeg
      temp = a(im,1)
      if (ktemp .lt. 0) temp = - temp
c--CALCULATED TRAVEL TIME
      kazem(k) = (ktemp * 180) + temp
c+++++++++++++++++ CALC DELAYS AND RESIDUALS ++++++++++++++++++
c--CALC DELAYS, OBS ARRIVAL TIME, AND VEL INDEPENDENTLY FOR P AND S
      mtcal(im) = 10000. * a(im,2)
*** ADDED
c--THIS IS A P WAVE
* Modify so that POS becomes inactive with multiple velocity models and the 
* S-wave models are called as separate (even numbered) models
      if ((kps .ne. 1).or.(nvmod.gt.1)) then
        psfac = 1.
      else
        psfac = pos
      end if
      if (kps. ne. 1) then
      temp2 = kp(k)
c--THIS IS AN S WAVE
      else
      temp2 = ks(k)
      end if
c--SET THE DELAY IN .0001 SEC FOR THIS STATION & MODEL
      if (kps.ne.1) then
        dly = jpd(1,j)
      else
        dly = jsd(1,j)
      end if
c--CALC TRAVEL TIME RESIDUAL
c--SET PARTIAL DERIVATIVES
c--(1)=DTDT,(2)=DTDY,(3)=DTDX,(4)=DTDZ
      r(im) = (.0001 * ((temp2 - (mtcal(im) * psfac)) - dly)) - t1
      if (forward) r(im)=0.0
      a(im,1) = 1.
c--SET LAT & LON PARTIAL DERIVATIVES
      temp = psfac * a(im,3)
      a(im,2) = - (temp * cos(azm))
c--SET DT/DZ, WHICH MAY BE UNUSED IF DEPTH IS FIXED
      a(im,3) = temp * sin(azm)
c--END OF PHASE LOOP
      a(im,4) = psfac * a(im,4)
* Keep derivatives for the mex file
      der4mex(im,1)=a(im,1)
      der4mex(im,2)=a(im,2)
      der4mex(im,3)=a(im,3)
      der4mex(im,4)=a(im,4)
*      print*,'im,a',im,a(im,1),a(im,2),a(im,3),a(im,4)
      
c++++++++++++++++ RESIDUAL WEIGHTING ++++++++++++++++++++
c--LOOP TO APPLY RESIDUAL WEIGHTING NRES TIMES
c--NRES WILL APPROXIMATE THE NUMBER OF VERY LARGE RESIDUALS
c  TO BE DISCARDED BEFORE INVERTING FOR THE HYPOCENTER
c--IF NRES=1, ONLY 1 VERY LARGE RESIDUAL WILL BE DISCARDED,
c  LEAVING ERRORS IN THE REMAINING DATA TO CONTAMINATE THE SOLUTION
   60 continue
      if (pdebug) then
        print*, 'hypoinv 2.7\n'
      end if

      do 80 i = 1, nres
      rmswt = 0.
      wnorm = 0.
c--ACCUMULATE RMSWT AND WEIGHTS
      nwr = 0
      do 65 im = 1, m
      wnorm = wnorm + (w(im) ** 2)
   65 rmswt = rmswt + ((w(im) * r(im)) ** 2)
      if (wnorm .eq. 0.) goto 500
c--DON'T SHRINK RESIDUAL WEIGHTING LIMITS IF RMSWT BECOMES TOO SMALL
      rmswt = sqrt(rmswt / wnorm)
      temp2 = rmswt
      if (temp2 .lt. rmscut) temp2 = rmscut
      temp = (rmsw2 - rmsw1) * temp2
c--LOOP TO CALC AND APPLY RESIDUAL WEIGHTING FOR ALL ARRIVALS
      wnorm = 0.
      do 70 im = 1, m
      if ((itr .ge. itrres) .and. lfreew) then
      if (w(im) .eq. 0.) goto 70
      res = (abs(r(im)) - (rmsw1 * temp2)) / temp
      if (res .gt. 1.) then
      w(im) = 0.
      goto 70
      end if
      if (res .gt. 0.) w(im) = w(im) * (.5 + (.5 * cos(pi * res)))
      end if
      wnorm = wnorm + w(im)
      nwr = nwr + 1
   70 continue
   80 continue
      if (pdebug) then
        print*, 'hypoinv 2.8\n'
      end if

* Optimize the origin time for calculation of RMSNORM
*-----------------New-starts------------------------------------
      otadj=0.
      otnorm=0.
      do 81 im=1,im
        otadj=otadj+r(im)*w(im)*w(im)
        otnorm=otnorm+w(im)*w(im)
   81 continue
      otadj=-otadj/otnorm
*-----------------New ends---------------------------------------
      wfac = nwr / wnorm
*      wnorm = 0.
      rmswt = 0.
      rmsgrid = 0.
      rms =0.
      nws = 0
c--NOW NORMALIZE WEIGHTS AND APPLY THEM TO PARTIAL DERIVATIVES
      nwr = 0
c--NORMALIZE WEIGHTS
* No No! Normalizing produces meaningless errors
* I use weighting to imply picking errors > RDERR so I want to keep it
* RMSWT - the residual with all weighting
* RMS   - The residual with input weighting
* RMSGRID - The residual with input weighting with OT adjustment
      do 95 im = 1, m
*      w(im) = w(im) * wfac
*      wnorm = wnorm + (w(im) ** 2)
c--COUNT WEIGHTED ARRIVALS
      rmswt = rmswt + ((r(im) * w(im)) ** 2)
      rmsgrid = rmsgrid + (((r(im)+otadj) * winput(im)) ** 2)
      rms = rms + (r(im)*winput(im)) ** 2
      if (w(im) .gt. 0.01) then
      nwr = nwr + 1
      k = ind(im)
      kps = k / 10000
      if (kps .ne. 0) nws = nws + 1
c--APPLY WEIGHTS TO PARTIAL DERIVS
      end if
      do 90 i = 1, n
c--LOAD THE DATA VECTOR R INTO THE N+1ST COL OF A FOR INVERSION IN SOLVE
   90 a(im,i) = a(im,i) * w(im)
   95 a(im,n + 1) = r(im) * w(im)
      if (pdebug) then
        print*, 'hypoinv 2.9\n'
      end if
c--TEST TO SEE IF WE STILL HAVE ENOUGH DATA AFTER ALL WEIGHTING
      rms=sqrt(rms / nwr)
      rmswt = sqrt(rmswt / nwr)
      rmsgrid = sqrt(rmsgrid / nwr)
      if ((nwr .lt. minphs) .and. lfreew) then
c--OPTIONALLY FORCE A SOLUTION WITHOUT DIST & RESIDUAL WEIGHTING
      lfreew = ijunk.ne.0
      if (.not. lfreew) then
      if ((iprloc.ge.1).or.(iprfor.ge.1))  then
        write(string, fmt=1005) 
        print*, string
      end if
 1005 format(' DISTANCE & RESIDUAL WEIGHTING CANCELLED\n')
      else
      goto 500
      end if
c--MAKE THIS THE LAST ITER IF 1) CHANGE IN RMS OR ADJ VECTOR IS SMALL
c  (ONLY IF THE DEPTH HAS BEEN FREED) OR 2) THE MAX NO. OF ITERATIONS 
c  IS REACHED (AND THE RMS DID NOT INCREASE LAST TIME)
c--BUT CONTINUE ITERATING IF DIS & RES WEIGHTS HAVENT BEEN APPLIED.
      end if
c--GO BACK TOWARD OLD SOLUTION IF RMS INCREASED LAST TIME
      if ((itr .gt. itrdis) .and. (itr .gt. itrres)) done = (((abs(
*    &oldrmswt - rmswt) .lt. drqt) .or. (rr .lt. dquit)) 
     &oldrmswt - rmswt) .lt. drqt) .and. (rr .lt. dquit)) 
     &.and. ((.not. lzfix) .or. zfix)) .or. ((itr .ge. itrlim)
     & .and. (rmswt .lt. (rmswtmin + rback)))
      if (.not.done) done=(itr.ge.itrlim)
      if ((done) .and. (itr.gt.1)) then
*        print*,'Hypoinverse iterations = ',itr
      end if
      if ((rmswt .gt. (rmswtmin + rback)) .and. (.not. done)) then
      jbac = jbac + 1
      oldrmswt = rmswt
      if (rmswt .lt. rmswtmin) rmswtmin = rmswt
c--BACKUP TOWARD OLD SOLUTION FOR FIRST TIME
      if (pdebug) then
        print*, 'hypoinv 2.10\n'
      end if
      if (jbac .eq. 1) then
      do 105 i = 1, 4
  105 y(i) = - (bacfac * y(i))
      rr = rr * bacfac
c--BACKUP TOWARD OLD SOLUTION FOR SECOND OR LATER TIME
      else
      do 100 i = 1, 4
  100 y(i) = (1. - bacfac) * y(i)
      rr = rr * (1. - bacfac)
      end if
      if (iprloc.ge.2) then
        write(string, fmt=1006) bacfac
        print*, string
      end if
 1006 format('RMS INCREASE - MOVE HYPO ',f4.2,' BACK\n')
      conerr = .true.
      goto 130
c+++++++++++++++ INVERT FOR HYPO ADJUSTMENT ++++++++++++++++++++++++++
c--DO INVERSION FOR 1 ITER, FINDING OTHER USEFUL MATRICES IF REQUESTED
      end if
c--SET CONVERGENCE ERROR FLAG (USED TO POST A '*' REMARK)
      if (iprloc.ge.5) then
 7011   format('\n1. lzfix = ' l1,'\n')
        write(string,fmt=7011) lzfix
        print*, string
      end if
      if (pdebug) then
        print*, 'hypoinv 2.11\n'
      end if
      call hysol(n, nlast, y, nfree, lzfix)
      if (pdebug) then
        print*, 'hypoinv 2.12\n'
      end if
      if (iprloc.ge.5) then
 7012   format('\n2. lzfix = ' l1,'\n')
        write(string,fmt=7012) lzfix
        print*, string
      end if
c--PREVENT HYPO FROM ITERATING INTO THE AIR
      conerr = .false.
      if ((z1 + y(4)) .lt. 0.) then
      if (iprloc.ge.2) then 
        write(string, fmt=1210) 
        print*, string
      end if
 1210 format('  AIRQUAKE PREVENTED\n')
      conerr = .true.
      temp = - ((dzair * z1) / y(4))
      y(4) = - (dzair * z1)
      do 110 i = 1, 3
  110 y(i) = y(i) * temp
c--DAMP DEPTH ADJUSTMENT IF TOO LARGE
      end if
      if (abs(y(4)) .gt. dzmax) then
      if (iprloc.ge.2) then
        write(string, fmt=1220) 
        print*, string
      end if
 1220 format('  DEPTH ADJUSTMENT DAMPED\n')
      conerr = .true.
      y(4) = (y(4) * dzmax) / (abs(y(4)) + dzmax)
c--SAVE RMS AND COMPUTE ADJUSTMENT VECTOR LENGTH
      end if
      oldrmswt = rmswt
      if (rmswt .lt. rmswtmin) rmswtmin = rmswt
      jbac = 0
      rr = 0.
      do 120 i = 2, 4
  120 rr = rr + (y(i) ** 2)
      if (pdebug) then
        print*, 'hypoinv 2.13\n'
      end if
c+++++++++++++++ PRINT INVERSION INFO +++++++++++++++++++++
c--GET COORDS IN DEG AND MIN, AND WRITE LOC FOR THIS ITERATION
c--LOCATION IS THAT PRIOR TO ADJUSTMENTS GIVEN
      rr = sqrt(rr)
  130 is = 'N'
      iw = 'W'
c--LATITUDE
      if (clat .lt. 0.) is = 'S'
      temp = abs(clat)
      lat = temp
c--LONGITUDE
      xltm = 60. * (temp - lat)
      if (clon .lt. 0.) iw = 'E'
      temp = abs(clon)
      lon = temp
c--OUTPUT ADJUSTMENTS TO PRINT FILE
      xlnm = 60. * (temp - lon)
c--PRINT HEADING
      if (done) then
        if ((iprloc.lt.2).and.(iprlast.ge.1)) then
          write(string,9001)itr
          print*, string
        end if
        iprloc=iprlast
        iprlast = -999
      end if
      if (pdebug) then
        print*, 'hypoinv 2.14\n'
      end if
* INFINTIE @@@ END
      if ((iprloc .ge. 2).or.(iprfor.ge.1)) then
      write(string, fmt=1010) 
      print*, string

c--PRINT ADJUSTMENT
 1010 format('  STARTING LOCATION AND ADJUSTMENTS (KM)\n',
     *'  ORIGIN   LAT N     LON W',
     &4x,' Z  NWR  RMS   DT   DLAT  DLON  DZ    RR  NF\n')
      write(string, fmt=1020) t1, lat, is, xltm, lon, iw, xlnm, z1
     &, nwr, rmswt, y, rr, nfree
 1020 format(2x,f5.2,i4,a1,f5.2,i4,a1,f5.2,f6.2,i3,
     &       f6.2,3f6.2,f5.2,f6.2,i3,'\n')
      print*, string

c--IF HYPOCENTER IS FIXED (ITRLIM=0) ADJUST ORIGIN TIME TO REMOVE AV. RE
cSIDUAL
      end if
      if (itrlim .eq. 0) then
      wnorm = 0.
      temp = 0.
      do 124 im = 1, m
      wnorm = wnorm + w(im)
  124 temp = temp + (r(im) * w(im))
      if ((iprloc.ge.1).or.(iprfor.ge.1)) then
        write(string, fmt=1221) 
        print*, string
      end if
 1221 format('  AVERAGE RESIDUAL REMOVED; O.T. ADJUSTED\n')
      t1 = t1 + (temp / wnorm)
      end if
c--OPTIONALLY LIST ALL STATIONS NOW
c+++++++++++++++++++++ ADJUST HYPOCENTER +++++++++++++++++++++
      if (itrlim.gt.0 .and. (.not.done)) then
        t1 = t1 + y(1)
        clat = clat + (y(2) / 111.19)
        clon = clon + (y(3) / (111.19 * cos(clat / rdeg)))
c--FREE THE FOCAL DEPTH ON NEXT ITER IF ADJUSTMENT IS SMALL ENOUGH
c  AND THE DEPTH IS NOT PERMANENTLY FIXED
        z1 = z1 + y(4)
      end if
      is = 'N'
      iw = 'W'
      if (clat .lt. 0.) is = 'S'
      temp = abs(clat)
      lat = temp
      xltm = 60. * (temp - lat)
      if (clon .lt. 0.) iw = 'E'
      temp = abs(clon)
      lon = temp
      xlnm = 60. * (temp - lon)
*      if ((iprloc.gt.0).or.(iprfor.ge.1)) call hylst
      call hylst
      if (done) goto 510
      nlast = n
      if (iprloc.ge.5) then
 7013   format('\n3. lzfix = ' l1,'\n')
        write(string,fmt=7013) lzfix
        print*, string
 7014   format('\nrr=',f10.4,' dxfix=',f10.4,' zfix',l1,'\n')
        write(string,fmt=7014) rr,dxfix,zfix
        print*, string
      end if
      n = 3
      if ((rr .lt. dxfix) .and. (.not. zfix)) then
      if ((iprloc.ge.2) .and. lzfix) then
        write(string, fmt=1230) 
        print*, string
      end if
 1230 format('  FREE DEPTH\n')
      lzfix = .false.
c--SOLVE FOR DEPTH IF IT IS NOT FIXED
      end if
      if (iprloc.ge.5) then
 7015   format('\n4. lzfix = ' l1,'\n')
        write(string,fmt=7015) lzfix
        print*, string
      end if
      if (.not. lzfix) n = n + 1
      goto 30
c*************** END ITERATION LOOP ***************************
c--ABANDON SOLUTION WITH INSUFFICIENT DATA
c--OUTPUT STATIONS HERE, SINCE IT WILL NOT BE DONE FROM MAIN PROG
  500 if ((iprloc.gt.0).or.(iprfor.ge.1)) then
        write(string, fmt=1052) nwr
        print*, string
        istat=43
      end if
c--FLAG THIS EVENT IF IT HAD CONVERGENCE PROBLEMS
 1052 format('NOT ENOUGH WEIGHTED RESIDUALS  nwr =',i2,'\n')
 510  return 
      end
