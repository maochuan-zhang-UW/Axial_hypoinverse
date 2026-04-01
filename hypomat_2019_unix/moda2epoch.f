      subroutine moda2epoch(iyr,imo,ida,ihr,imn,sec,epoch)
* Converts a year, month, day, hour, minite, second to a 
* double time in seconds with respect to the begining of 1970
* Requires a date with a positive epoch time and "4-digit" year

      real*8 epoch
      logical leap
      integer idim(13)

      data idim /31,28,31,30,31,30,31,31,30,31,30,31,1/

      if (iyr.lt.1970) then
        print*, 'moda2epoch - Year must be >= 1970'
        epoch = -1.0d0
      end if

      epoch = 0.0
      iyrhold = iyr
      do while (iyr.gt.1970)
        iyr = iyr - 1
        leap= .false.
        epoch = epoch + 365.0 * 86400.0
        if (mod(iyr,4).eq.0) leap=.true.
        if (mod(iyr,100).eq.0) leap=.false.
        if (leap) then
          epoch = epoch + 86400.0
        end if
      end do

      iyr = iyrhold
      leap = .false.
      if (mod(iyr,4).eq.0) leap=.true.
      if (mod(iyr,100).eq.0) leap=.false.
      if (leap) idim(2)=29

      jda=0
      do i=1,imo-1
        jda = jda + idim(i)
      end do
      jda = jda + ida
      epoch = epoch + (jda-1)*86400.0d0+ihr*3600.0d0+imn*60.0d0+sec

      return
      end 
