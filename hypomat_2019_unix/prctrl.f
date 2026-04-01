      subroutine prctrl

      include 'HYPCOM.'
      character*24 dat

      character*10 name(60)
      data name /'ixyin','ixyout',
     *           'iprctrl','iprstat','iprvel','iprphase','iprloc',
     *           'iprlast','iprfor','ijunk','itrlim',
     *           'itrdis','itrres','idlytype','minsta',
     *           'inomexerr','minphs','iwtno','iwtyes',
     *           'NOT USED','NOT USED','NOT USED','NOT USED','NOT USED',
     *           'NOT USED','NOT USED','NOT USED','NOT USED','NOT USED',
     *           'NOT USED',
     *           'rlon0','rlat0',
     *           'ztrdflt','rderr','swt','pos','datum',
     *           'vstatic','ercof','dquit','drqt','dxfix',
     *           'dzmax','dzair','damp','eigtol','rback',
     *           'bacfac','discut','disw1','disw2','rmscut',
     *           'rmsw1','rmsw2','rnetmax','tnetmax','NOT USED',
     *           'NOT USED','NOT USED','NOT USED'/

      call fdate(dat)
      if (imex.eq.1) then
        write(string, fmt=1000) dat 
      elseif (imex.eq.2) then
        write(string, fmt=1001) dat
      end if
      print*, string
 1000 format('\nHYPOINV - Matlab MEX Version 2.0 (6/05)\n', 
     *'  based upon HYPOINVERSE (6/88 Version)\n  run on ',a24,'\n\n')
 1001 format('\nHYPOFOR - Matlab MEX Version 2.0 (6/05)\n', 
     *'  based upon HYPOINVERSE (6/88 Version)\n  run on ',a24,'\n\n')
 
      if (iprctrl.gt.0) then 
        write(string,9000)
        print*, string
        do i=1,30
          write(string,9001)i,name(i),ictrl(i)
          print*, string
        end do
        do i=1,30
          write(string,9002)i+30,name(i+30),rctrl(i)
	  print*, string
        end do
      end if
      string='\n\n '
      print*, string
 9000 format('CONTROL parameters\n',
     *       ' Index     Name           Value\n')
 9001 format(i5,4x,a10,8x,i4,'\n')
 9002 format(i5,4x,a10,4x,f8.3,'\n')

      return
      end
