      subroutine prvel

      include 'HYPCOM.'

      write(string, fmt=1004) 
      print*, string
 1004 format('VELOCITY MODEL - HOMOGENEOUS LAYERS\n')
      do i = 1, nvmod
        write(string, fmt=1003) i 
        print*, string
 1003   format('  MODEL =',i2,'\n')
        write(string, fmt=1005) 
        print*, string
 1005   format('  LAYER  VELOCITY  DEPTH\n')
        do j = 1, lay(i)
          write(string, fmt=1006) j, vel(j,i), d(j,i)
          print*, string
 1006     format(i6,2x,2f8.3,'\n')
        end do
        string='\n\n'
        print*, string
      end do
      

      return
      end
