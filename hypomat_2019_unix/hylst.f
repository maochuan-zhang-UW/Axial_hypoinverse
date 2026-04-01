      subroutine hylst()
* A messy routine - Removed a lot 
c--DOES FINAL OUTPUT OF EVENT DATA BY STATION FOR HYPOINVERSE
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
      dimension nsou(3)
      character c1*1, c3*3 
      character  star*1, xlabl(4)*1, sta*5
      data xlabl / 'O', 'Y', 'X', 'Z' /
* Initialize variables to avoid compile time warnings
      j = 0
      lpwt = 0
      lswt = 0
c On last iteration
c--OUTPUT EIGENDATA AND ERROR ELLIPSE
c--OUTPUT HEADING & EIGENVALUES
      if ((iprloc .ge. 4).or.(iprfor.ge.2)) then
      write(string, fmt=1100) eigval
      print*, string
c--COMPUTE STANDARD DEVIATIONS
 1100 format('\n  EIGENVALUES\n',3x,'(',f5.2,3f6.2,')\n\n',3x,
     &'  EIGENVECTORS OF ADJUSTMENT',16x,'COVARIANCE',10x,'ERRORS\n')
      do 150 i = 1, 4
c--OUTPUT EIGENVECTORS, COVARIANCE, STD. DEV. & ERROR ELLIPSE
      temp = sqrt(covar(i,i))
      write(string, fmt=1101) xlabl(i), (v(i,j),j = 1, 4), (covar(i,j),
     &j = 1, 4), temp
 1101 format(2x,a1,3x,f5.2,3(f6.2),8x,f6.2,3(1x,f6.2),2x,f7.2,'\n')
       print*, string
  150  continue
c--PRINT ERROR ELLIPSE AXES
      end if
      if ((iprloc .ge. 4).or.(iprfor.ge.2)) then
        write(string, fmt=1102) (serr(i), iaz(i), idip(i),i = 1, 3)
        print*, string
      end if
 1102 format('\n','  ERROR ELLIPSE :   < SERR  AZM  DIP >',
     *       3('\n',19x,f7.2,2i5))
 1001 format(f6.2)
 1002 format(f4.2)
 1003 format(f4.1)
 1004 format(i4)
 1009 format(f5.2)
c--ADJUST ORIGIN IF EVENT HAS ITERATED INTO ANOTHER MINUTE.
c  AT FIRST, NT IS THE TIME SHIFT IN MINUTES, THEN IN HOURS.
c  DO NOT ADJUST TIME IF EVENT IS STILL BEING LOCATED.
c  NSHIF IS THE SHIFT IN .0001 SEC TO SUBTRACT FROM P & S TIMES
 1010 format(i1)
      nshif = 0
      if (done) then
      nt = (t1 + 600.) / 60.
      nt = nt - 10
      t1 = t1 - (nt * 60.)
      kmin = kmin + nt
      nshif = nt * 600000
*      if (iabs(nshif) .gt. 24000) then
*      if (iprloc.ge.2) then
*        write(string,1035)kyear, kmonth, kday, khour, kmin
        print*, string
*      end if
* 1035 format(5i3,'\n')
*      nshif = isign(24000,nshif)
*      end if
      nt = (kmin + 60.) / 60.
      nt = nt - 1
      kmin = kmin - (nt * 60)
c--ADJUST ORIGIN IF EVENT HAS ITERATED INTO ANOTHER DAY
      khour = khour + nt
      if (khour .lt. 0) then
      kday = kday - 1
      khour = khour + 24
      end if
c--COUNT THE FIRST MOTIONS AND GET THE DOMINANT DATA SOURCE
      end if
      do i = 1, 3
      nsou(i) = 0
      end do
c--LOOP OVER ALL STATIONS
c--REPORT THE MOST FREQUENT DATA SOURCE CODE
c--COMPUTE LARGEST GAP AS MAXGAP
c--CALC DISTANCE TO NEAREST STA & NUMBER OF FIRST MOTIONS
      maxgap = 0
c--EXAMINE ALL POSSIBLE GAPS FOR THE LARGEST BETWEEN ADJACENT STATIONS
      ktemp = 3270000
c--DONT COUNT UNWEIGHTED STATIONS IN GAP OR MINDIS
      do 30 im = 1, m
c--REMOVE S FLAG FROM STATION INDEX
      if (w(im) .lt. .1) goto 30
      k = ind(im)
c--FIND LEAST STATION DISTANCE
      if (k .gt. 10000) k = k - 10000
      if (kdis(k) .lt. ktemp) ktemp = kdis(k)
      mingap = 360
c--INNER STATION LOOP
      laz1 = kazem(k) / 180
      do 20 i = 1, m
      if ((i .eq. im) .or. (w(i) .lt. .1)) goto 20
      k2 = ind(i)
      if (k2 .gt. 10000) k2 = k2 - 10000
      laz2 = kazem(k2) / 180
      jgap = laz1 - laz2
      if (jgap .le. 0) jgap = jgap + 360
      if (jgap .lt. mingap) mingap = jgap
   20 continue
      if (mingap .gt. maxgap) maxgap = mingap
c--SET DISTANCE TO CLOSEST STATION & REAL MAGNITUDE WEIGHTS
   30 continue
      dmin = ktemp * .0005
c++++++++++++++ OUTPUT THE LOCATION +++++++++++++++++
c--OUTPUT TO ARCHIVE FILE, USING ARCHIVE FILE UNIT NUMBER
c--OUTPUT TO PRINTER
c--STORE & OUTPUT MAGNITUDES AS A STRING WHICH IS BLANK IF NONE PRESENT
      if ((iprloc.ge.2).or.(iprfor.ge.1).or.
     *    ((iprloc.eq.1).and.(iprlast.eq.-999)).or.
     *   ((itr.eq.1).and.(iprloc.ge.1))) then
c--OUTPUT LOCATION TO PRINT FILE
      write(string, fmt=1027) 
      print*, string
      end if
 1027 format('\n  SOLUTION\n  ITER YR MO DA  --ORIGIN--  --',
     &'LAT N-  --LON W--  DEPTH   RMS   ERH   ERZ\n')
      if ((iprloc.ge.1).or.(iprfor.ge.1)) then
      write(string,1028) min(itr,itrlim),kyear, kmonth, kday, khour, 
     &kmin, t1, lat, is, xltm, lon, iw, xlnm, z1, rmswt, erh, erz 
      print*, string
      end if
 1028 format(2x,i3,2x,i2,2('-'
     &,i2),2x,2i2.2,f6.2,i4,a1,f5.2,i5,a1,f5.2,f7.2,3f6.2,'\n')
      if ((iprloc.ge.2).or.(iprfor.ge.1))  then
      write(string, fmt=1029) 
      print*, string
 1029 format('\n  NSTA NPHS  DMIN       GAP ITR     NWR NWS\n') 
      write(string, fmt=1030) ksta, m, dmin,  maxgap, itr, nwr, nws
      print*, string
 1030 format(1x,i4,i5,f6.1,2x,4x,2i4,4x,2i4,'\n')
c+++++++++++++++ PRINT OUT THE STATION LIST +++++++++++++++++++++++
      end if
      mout = 0
      if ((iprloc .ge. 3).or.(iprfor.ge.1))  then
        write(string, fmt=1031) 
        print*, string
 1031 format('\n','  PHASE INFO','\n',
     *'   STA   DIST  AZM  AN  P/S  (  TOBS  -TCAL',
     &'  -DLY) =  RES     WT   INFO\n')
      end if
c--LIST STATIONS IN DISTANCE ORDER
c--LSTDIS IS THE LEAST REMAINING DISTANCE AND WILL BE PRINTED ON THIS PA
cSS
c--NXTDIS IS THE NEXT TO LEAST REMAINING DISTANCE,
c--AND WILL BE PRINTED ON THE NEXT PASS
c--START OUTER STATION LOOP
      nxtdis = -1
   40 lstdis = nxtdis
      nxtdis = 3270000
c--START INNER STATION LOOP
      klsta = -1
c--DETERMINE STATION INDEX & WHETHER IT IS P OR S
      do 90 im = 1, m
      k = ind(im)
      kps = k / 10000
      k = k - (10000 * kps)
      k1 = kdis(k)
      if (k1 .ne. lstdis) then
      if ((k1 .gt. lstdis) .and. (k1 .lt. nxtdis)) nxtdis = k1
      goto 90
      end if
c--WRITE A LINE OF PHASE ARRIVAL DATA FOR THIS STATION
c--PREPARE STATION INFO
      mout = mout + 1
      if (k .eq. klsta) goto 60
c--DECODE DISTANCE, AZIMUTH AND EMERGENCE ANGLE
      j = kindx(k)
      dist = k1 * .0005
      kaz = kazem(k) / 180
      kem = iabs(kazem(k) - (180 * kaz))
c--DECODE CALCULATED TRAVEL TIME
      if (kaz .lt. 0) kaz = kaz + 360
c--NOW STORE XMAG AND FMAG AND WEIGHTS AS ALPHAMERIC CODE
      tcal = .0001 * mtcal(im)
c--USE KCAL INSTEAD OF JCAL IF KCAL IS PRESENT
      lswt = kwt(k) / 1000
c--GIVE THESE A VALUE FOR ARCHIVE OUTPUT IN CASE AN ARRIVAL IS NOT PRESE
cNT
      lpwt = kwt(k) - (lswt * 1000)
      imporp = 0
      impors = 0
      kpwt = 0
      kswt = 0
      kpres = 0
      ksres = 0
      kpdly = 0
c--OBSOLETE WAY OF GETTING STATION DELAY
c60	TEMP=.01*(DLYBAL*JPD2(J)+(1.-DLYBAL)*JPD1(J))
c--SET STATION P DELAY
      ksdly = 0
   60 temp = .0001 * jpd(1,j)
c--PREPARE ARRIVAL TIME INFO, BUT FIRST DECIDE IF THIS IS P OR S
c--ASSUME A P ARRIVAL
      if (kps .eq. 0) then
      dly = temp
      kpdly = nint(10000. * dly)
      c3 = kprk(k)
      c1 = ' '
      lwt = lpwt
      kp(k) = kp(k) - nshif
      sec = kp(k) * .0001
      imporp = import(im)
      kpwt = 100. * w(im)
c--ASSUME AN S ARRIVAL
      else
*      dly = pos * temp
      dly = .0001 * jsd(1,j)
      ksdly = nint(10000. * dly)
      c3 = ksrk(k)
      c1 = 'S'
      lwt = lswt
      ks(k) = ks(k) - nshif
      sec = ks(k) * .0001
      if (nvmod.eq.1) then
        tcal = tcal * pos  
      end if
      impors = import(im)
      kswt = 100. * w(im)
c--SET PARAMETERS COMMON TO BOTH P & S
      end if
      tobs = sec - t1
c--OUTPUT WEIGHT AS A STRING
      ximpor = import(im) * .001
c--FLAG STATIONS WHICH USED AN ALTERNATE MODEL
c--OUTPUT RESIDUAL AS A STRING AND FLAG IT IF LARGE
      star = ' '
      res = (tobs - tcal) - dly
      if (c3 .ne. '   ') then
c--FLAG READING WITH A * IF LARGE OR AN X IF READING NOT USED
      if (abs(res) .gt. .5) star = '*'
      if ((lwt .gt. 99) .or. (kpswt(k) .ne. ' ')) then
        star = 'X'
      end if
c--SET & THEN LIMIT P & S RESIDUALS AS INTEGERS FOR OUTPUT TO ARCHIVE FI
cLE
      end if
c--P WAVE
      if (kps .eq. 0) then
      kpres = nint(10000. * res)
      if (kpres .gt. 999999) kpres = 999999
      if (kpres .lt. (-99999)) kpres = -99999
c--S WAVE
      else
      ksres = nint(10000. * res)
      if (ksres .gt. 999999) ksres = 999999
      if (ksres .lt. (-99999)) ksres = -99999
      end if
c--PRINT ARRIVAL TIME INFORMATION FOR ONE STATION
      sta = stanam(j)
      if ((iprloc .ge. 3).or.(iprfor.ge.1))   then
c--WRITE ALL DATA FOR FIRST PHASE (WHICH IS A P UNLESS ONLY S WAS GIVEN)
      write(string, fmt=1032) sta, dist
     &, kaz, kem, c3, tobs, tcal, dly, res, star, w
     &(im),  ximpor
      print*, string
 1032 format
     &(1x,a5,2x,f5.1,1x,2i4,3x,a3,1x,2f7.2,f6.2,1x,f7.2,a1,
     &f6.2,1x,f6.3,'\n')
c--WRITE ONLY ARRIVAL TIME INFO FOR AN S FOLLOWING A P
      end if
c---------------------------------------------------------------
c--WRITE A RECORD CONTAINING ALL STATION INFO TO AN ARCHIVE FILE
c--DON'T WRITE A LINE YET IF S ARRIVAL IS TO COME
      if (im .lt. m) then
      i = ind(im + 1)
      k1 = i / 10000
      k1 = i - (k1 * 10000)
      if (k .eq. k1) goto 80
      end if
      ktemp = kdis(k) / 2
      if (ktemp .gt. 999999) ktemp = 999999
   80 klsta = k
   90 continue
c--OUTPUT TERMINATOR LINE TO ARCHIVE FILE IF NO MORE PHASE CARDS REMAIN
      if (mout .lt. m) goto 40
c--FIRST WRITE UNKNOWN STATIONS SAVED BY HYPHS, IF ANY
      if ((iprloc.ge.1).or.(iprfor.ge.1))   then 
*        string='\n'
*        print*, string
      end if
      return 
      end
