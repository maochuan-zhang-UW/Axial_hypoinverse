      subroutine epoch2moda(epoch,iyr,imo,ida,ihr,imn,sec)
* Converts an epoch time in seconds since the start of 1970
* to year, month, day, hour, min, second
* Epoch time must be positive

      real*8 epoch,epochmatch,epochhold
      logical leap
      integer idim(13)
      data idim /31,28,31,30,31,30,31,31,30,31,30,31,1/

      if (epoch.lt.0.0d0) then
        print*, 'epoch2moda.f - Epoch time mut be >= 0'
        iyr = -1
        imo = 0
        ida = 0
        ihr = 0
        imn = 0
        sec = 0.0
      end if

      epochhold=epoch

      iyr = 1969
      epochmatch = 0
      do while (epochmatch.le.epoch)
        iyr = iyr + 1
        epochmatch = epochmatch + 365.0 * 86400.0
        leap=.false.
        if (mod(iyr,4).eq.0)leap=.true.
        if (mod(iyr,100).eq.0)leap=.false.
        if (leap) then
           epochmatch = epochmatch + 86400.0
        end if
      end do
      epochmatch = epochmatch - 365.0 * 86400.0
      if (leap) then
        epochmatch = epochmatch + 86400.0
      end if

      if (leap) idim(2)=29
      epoch = epoch - epochmatch

      imo = 1
      ida = epoch/(86400)+1
      epoch = epoch-(ida-1)*86400.0d0
      do while ((ida-idim(imo)).gt.0)
        ida = ida - idim(imo)
        imo = imo + 1
      end do
      ihr = epoch/3600
      epoch = epoch -ihr * 3600.0d0
      imn = epoch / 60
      epoch = epoch - imn * 60.0d0
      sec = epoch

      epoch = epochhold

      return
      end

