c--GIVEN DEPTH & DISTANCE, THIS ROUTINE CALCULATES TRAVEL TIME, ITS
c--DERIVATIVES AND EMERGENCE ANGLES AT THE SOURCE FOR ALL ARRIVALS.
c  USES HOMOGENEOUS LAYER VELOCITY MODELS & ALGORITHMS OF HYPOLAYR/HYPO7
c 1
      subroutine hytrh()
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
      dimension tinj(nlyr+1), didj(nlyr+1), tr(nlyr)
* Initialize variables to avoid compile time warnings
      jj = 0
      tmin = 0.0
      k = 0
c--THE FOLLOWING ARE PASSED THRU THE ARRAY A:
c DTDR	!TT DERIV WRT DISTANCE
c DTDZ	!TT DERIV WRT DEPTH
c T	!TRAVEL TIME
c AIN	!ANGLE OF EMERGENCE AT SOURCE
c 15 "hytrh.for"
      zsq = z1 * z1
c--LOOP OVER ALL ARRIVALS
c 16 "hytrh.for"
c--FIND STATION INDEX AND REMOVE KPS AS AN S FLAG
      do 280 i = 1, m
c 21 "hytrh.for"
      ki = ind(i)
      kps = ki / 10000
      ki = ki - (10000 * kps)
c--DETERMINE THE MODEL NO. TO ACTUALLY USE FOR THIS STATION
c 24 "hytrh.for"
      j = kindx(ki)
c 27 "hytrh.for"
      md = kmod(i)
*      print*,'i md ki j m',i,md,ki,j,m
c--FIND STATION DISTANCE
c 28 "hytrh.for"
c--JL IS THE LAYER IN WHICH THE HYPOCENTER LIES
      dx = kdis(ki) * .0005
*      print*,'Range',ki,dx,z1
c 34 "hytrh.for"
      nl = lay(md)
      do 10 l = 1, nl
C FIXED gt to ge to make the damn thing work 10/21/98 WILCOCK
      if (d(l,md) .ge. z1) then
      jj = l
      jl = l - 1
* If event is just below a boundary move it just above
      if ((z1-d(jl,1)).lt.0.001) then
        if (jl.gt.1) then
          z1 = d(jl,1)-0.001
          zsq = z1 * z1
          jj = jj-1
          jl = jl-1
        end if
      end if
      goto 30
      end if
   10 continue
c--CALC SOME BASIC PARAMETERS FOR THIS MODEL
c 42 "hytrh.for"
      jl = nl
c 45 "hytrh.for"
   30 tkj = z1 - d(jl,md)
c--IF HYPO IS IN HALFSPACE (BOT LAYER), THEN ALL RAYS GO UP
c 46 "hytrh.for"
      tkjsq = (tkj ** 2) + 0.000001
c 48 "hytrh.for"
      if (jl .eq. nl) goto 100
c--DETERMINE DIST OF CLOSEST CRITICALLY REFRACTED RAY XOVMAX
c 49 "hytrh.for"
      tmin = 999.99
c 52 "hytrh.for"
      do 40 l = jj, nl
      sqt = sqrt(vsq(l,md) - vsq(jl,md))
      tinj(l) = hytid(jl,l,md) - ((tkj * sqt) / (vel(l,md) * vel(jl,md))
     &)
c 55 "hytrh.for"
   40 didj(l) = hydid(jl,l,md) - ((tkj * vel(jl,md)) / sqt)
      xovmax = ((vel(jj,md) * vel(jl,md)) * (tinj(jj) - hytid(jl,jl,md))
     &) / (vel(jj,md) - vel(jl,md))
c 59 "hytrh.for"
      do 70 l = jj, nl
      tr(l) = tinj(l) + (dx / vel(l,md))
      if ((tr(l) .gt. tmin) .or. (didj(l) .gt. dx)) goto 70
      k = l
      tmin = tr(l)
   70 continue
c--TRAVEL TIME & DERIVATIVES FOR REFRACTED WAVE
c 65 "hytrh.for"
      if (dx .lt. xovmax) goto 90
c 68 "hytrh.for"
   80 t = tr(k)
      dtdr = 1.0 / vel(k,md)
      dtdz = - (sqrt(vsq(k,md) - vsq(jl,md)) / (vel(k,md) * vel(jl,md)))
      anin = - (vel(jl,md) / vel(k,md))
c--DIRECT WAVE WITH EARTHQ IN TOP LAYER
c 72 "hytrh.for"
      goto 260
c 75 "hytrh.for"
   90 if (jl .ne. 1) goto 100
      sqt = sqrt(zsq + (dx ** 2))
      tdj1 = sqt / vel(1,md)
c--TRAVEL TIME & DERIVATIVES FOR DIRECT WAVE IN FIRST LAYER
c 78 "hytrh.for"
      if (tdj1 .ge. tmin) goto 80
c 81 "hytrh.for"
      t = tdj1
      dtdr = dx / (vel(1,md) * sqt)
      dtdz = z1 / (vel(1,md) * sqt)
      anin = dx / sqt
c--FIND A DIRECT WAVE THAT WILL EMERGE AT THE STATION
c 85 "hytrh.for"
      goto 260
c 88 "hytrh.for"
  100 xbig = dx
      xlit = (dx * tkj) / z1
      ub = xbig / sqrt((xbig ** 2) + tkjsq)
      ul = xlit / sqrt((xlit ** 2) + tkjsq)
      ubsq = ub ** 2
      ulsq = ul ** 2
      delbig = (tkj * ub) / sqrt(1.000001 - ubsq)
      dellit = (tkj * ul) / sqrt(1.000001 - ulsq)
      j1 = jl - 1
      do 110 l = 1, j1
      delbig = delbig + ((thk(l,md) * ub) / sqrt((vsq(jl,md) / vsq(l,md)
     &) - ubsq))
c--SHOOT UP TO 25 RAYS TO ITERATIVELY FIND THE STATION BY TRAPPING
c--IT BETWEEN TWO RAYS
c 99 "hytrh.for"
  110 dellit = dellit + ((thk(l,md) * ul) / sqrt((vsq(jl,md) / vsq(l,md)
     &) - ulsq))
c 103 "hytrh.for"
      do 170 ll = 1, 250
      xtest = delbig - dellit
      if (xtest .lt. .005) goto 180
      xtr = xlit + (((dx - dellit) * (xbig - xlit)) / xtest)
      u = xtr / sqrt((xtr ** 2) + tkjsq)
      usq = u ** 2
      delxtr = (tkj * u) / sqrt(1.000001 - usq)
      do 120 l = 1, j1
  120 delxtr = delxtr + ((thk(l,md) * u) / sqrt((vsq(jl,md) / vsq(l,md))
     & - usq))
c--STATION IS FOUND WHEN RAY IS WITHIN .005 KM
c 112 "hytrh.for"
      xtest = dx - delxtr
c 114 "hytrh.for"
      if (abs(xtest) .le. 0.005) goto 190
      if (xtest .lt. 0.) then
      xbig = xtr
      delbig = delxtr
      else
      xlit = xtr
      dellit = delxtr
      end if
      if ((ll .gt. 10) .and. (u .gt. .9999)) goto 190
  170 continue
c 125 "hytrh.for"
  180 xtr = 0.5 * (xbig + xlit)
      u = xtr / sqrt((xtr ** 2) + tkjsq)
c--IF U IS TOO NEAR 1, COMPUTE TDIR AS WAVE ALONG THE TOP OF LAYER JL
c 127 "hytrh.for"
      usq = u ** 2
c 130 "hytrh.for"
  190 if (u .gt. .9999) then
      tdc = hytid(jl,jl,md) + (dx / vel(jl,md))
      if ((jl .ne. nl) .and. (tdc .ge. tmin)) goto 80
      t = tdc
      dtdr = 1. / vel(jl,md)
      dtdz = 0.
      anin = 0.99999
      goto 260
c--TRAVEL TIME & DERIVATIVES FOR DIRECT WAVE BELOW FIRST LAYER
c 138 "hytrh.for"
      end if
c 141 "hytrh.for"
      tdir = tkj / (vel(jl,md) * sqrt(1. - usq))
      do 240 l = 1, j1
  240 tdir = tdir + ((thk(l,md) * vel(jl,md)) / (vsq(l,md) * sqrt((vsq(
     &jl,md) / vsq(l,md)) - usq)))
      if ((jl .ne. nl) .and. (tdir .ge. tmin)) goto 80
      t = tdir
      srr = sqrt(1. - usq)
      srt = srr ** 3
      alfa = tkj / srt
      beta = (tkj * u) / (vel(jl,md) * srt)
      do 250 l = 1, j1
      stk = sqrt((vsq(jl,md) / vsq(l,md)) - usq) ** 3
      vtk = thk(l,md) / (vsq(l,md) * stk)
      alfa = alfa + (vtk * vsq(jl,md))
  250 beta = beta + ((vtk * vel(jl,md)) * u)
      dtdr = beta / alfa
      dtdz = (1. - ((vel(jl,md) * u) * dtdr)) / (vel(jl,md) * srr)
      anin = u
  260 ain = rdeg * asin(anin)
      if (ain .lt. 0.) ain = ain + 180.
c--END OF STATION LOOP
c 161 "hytrh.for"
      ain = 180. - ain
c 164 "hytrh.for"
  270 a(i,1) = ain
      a(i,2) = t
      a(i,3) = dtdr
  280 a(i,4) = dtdz
c 169 "hytrh.for"
      return 
c**************************************************
c 170 "hytrh.for"
      end
c--CALLED BY HYTRH IN PROGRAM HYPOINVERSE
      function hydid(j, ml, md)
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
c 176 "hytrh.for"
      hydid = 0.
      if (ml .eq. 1) goto 110
      do 20 l = 1, ml - 1
      sqt = sqrt(vsq(ml,md) - vsq(l,md))
      dm = (thk(l,md) * vel(l,md)) / sqt
      flj = 1.
      if (l .ge. j) flj = 2.
      hydid = hydid + (flj * dm)
   20 continue
  110 return 
c*********************************************************
c 186 "hytrh.for"
      end
      function hytid(j, ml, md)
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
c 192 "hytrh.for"
      hytid = 0.
      if (ml .eq. 1) goto 110
      do 20 l = 1, ml - 1
      sqt = sqrt(vsq(ml,md) - vsq(l,md))
      tim = (thk(l,md) * sqt) / (vel(l,md) * vel(ml,md))
      flj = 1.
      if (l .ge. j) flj = 2.
      hytid = hytid + (flj * tim)
   20 continue
  110 return 
      end
