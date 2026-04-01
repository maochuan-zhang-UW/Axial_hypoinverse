      subroutine prstat
* Print Station data

      include 'HYPCOM.'

      write(string, fmt=1009) 
      print*, string
 1009 format('STATION LIST\n',
     *       '  NO    NAME  --LAT---  ---LON---  PDLY   SDLY    PSWT\n')
      do j=1,jsta
        xltm = abs(jlatm(j)) * .0001
        xlnm = abs(jlonm(j)) * .0001
        pd = .0001 * jpd(1,j)
        sd = .0001 * jsd(1,j)
        pwt=1.0
        ktemp = iabs(jlatd(j))
        ktemp2 = iabs(jlond(j))
        iw = 'W'
        is = 'N'
        if ((jlatd(j) .lt. 0) .or. (jlatm(j) .lt. 0.)) is = 'S'
        if ((jlond(j) .lt. 0) .or. (jlonm(j) .lt. 0.)) iw = 'E'
        write(string, fmt=1001)j,stanam(j), 
     *    ktemp,is,xltm,ktemp2,iw,xlnm,pd,sd,pwt
        print*, string
 1001   format(i4,3x,a5,i4,a1,f5.2,i5,a1,f5.2,f6.2,2x,f6.2,2x,f5.2,'\n')
      end do
      string='\n\n'
      print*, string

      return 
      end
