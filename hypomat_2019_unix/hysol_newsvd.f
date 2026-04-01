      subroutine hysol(n, nlast, y, nfree, lzfix)
      logical withu, lzfix
      include 'HYPCOM.'
c--COMMON BLOCK INCLUDE FILE FOR HYPOINVERSE
      dimension y(4), v3(3, 3), tsvd(mmax)
      dimension dum(mmax)
      if (pdebug) then
        print*, 'hypoinv 2.11.1\n'
      end if
      do 2 i = 1, 4
c--OBTAIN THE SVD OF MATRIX A.
c--THE DATA VECTOR OF TT RESIDUALS R IS INPUT IN THE N+1ST COL OF A.
c--A IS REPLACED BY U AND R IS REPLACED BY UT*R IN SVD.
    2 eigval(i) = 0.
c--NFREE IS THE ACTUAL DEGREES OF FREEDOM USED
c--(THE NO. OF EIGENVALUES > EIGTOL)
      if (iprloc.ge.5) then
        print*, '\nSVD Inputs\n\nM N\n'
 9000   format(i4,i4,'\n')
        write(string,fmt=9000) m,n
        print*, string
        print*, '\nA\n'
 9001   format(4f16.10)
        do ii=1,m
          write(string,fmt=9001) (a(ii,jj),jj=1,n)
	  print*, string
        end do
      end if
*      call hysvd(a, eigval, v, mmax, 4, m, n, 1, withu, .true., tsvd)
      if (iprloc.ge.5) then
 9011   format('1. withu = ' l1,'\n')
        write(string,fmt=9011) withu
        print*, string
      end if
      do jj=1,m
        dum(jj) = a(jj,n+1)
        a(jj,n+1) = 0.0
      end do
      if (pdebug) then
        print*, 'hypoinv 2.11.3\n'
      end if
      call svd(mmax, 4, m, n, a, umat, v, eigval, 1)
      if (pdebug) then
        print*, 'hypoinv 2.11.4\n'
      end if
c put UT*(n+1)th column of A into (n+1)th column of A  
      do ii=1,n
        do jj=1,m
          a(ii,n+1) = a(ii,n+1) + umat(jj,ii)*dum(jj)
        end do
      end do
* Uncomment the following line for the equivalent of hysol.f with 
* withu = .false
*      call svd(mmax, 4, m, n, a, umat, v, eigval, 3)
c put U into A
      do ii=1,n
        do jj=1,m
          a(jj,ii) = umat(jj,ii)
        end do
      end do
      if (iprloc.ge.5) then
 9012   format('2. withu = ' l1,'\n')
        write(string,fmt=9012) withu
        print*, string
 9002   format(f16.10 '\n')
        do ii=1,n
          write(string,fmt=9002) eigval(ii)
          print*, string
        end do
        print*, '\nA = U + 1 column\n'
 9003   format(5f16.10)
        do ii=1,m
          write(string,fmt=9003) (a(ii,jj),jj=1,n+1)
          print*, string
        end do
        print*, 'V'
 9004   format(4f16.10)
        do ii=1,n
          write(string,fmt=9004) (v(ii,jj),jj=1,n)
          print*, string
        end do
      end if
c 19 "hysol.for"
      nfree = 0
      if (pdebug) then
        print*, 'hypoinv 2.11.5\n'
      end if
      do 5 i = 1, n
      if (eigval(i) .gt. eigtol) nfree = nfree + 1
c--CALCULATE ADJUSTMENT VECTOR Y AS V*S**-1*(UT*R)
c 22 "hysol.for"
    5 continue
      if (iprloc.ge.5) then
        print*, 'n & nfree'
 9024   format(i6,i6'\n')
        print*, string
      end if
c 25 "hysol.for"
      do 10 i = 1, 4
      y(i) = 0.
      if (i .gt. n) goto 10
      do 8 j = 1, nfree
    8 y(i) = y(i) + ((v(i,j) * a(j,n + 1)) / eigval(j))
c--DAMP THE ADJUSTMENT VECTOR
c--USE EXTRA DAMPING IF THE SOLUTION IS NOT CONVERGING QUICKLY
c 30 "hysol.for"
   10 continue
      if (iprloc.ge.5) then
        print*, 'y'
        write(string,fmt=9004) (y(ii),ii=1,4)
        print*, string
      end if
c 34 "hysol.for"
      i = itrlim * .6
      temp = damp
      if (itr .gt. i) temp = .5 * damp
      do 11 i = 1, 4
c--CALCULATE IMPORTANCE VECTOR AS TRACE OF INFORMATION MATRIX U*UT
c 38 "hysol.for"
   11 y(i) = y(i) * temp
c 41 "hysol.for"
*      if (iprloc.ge.1) then
      if (pdebug) then
        print*, 'hypoinv 2.11.6\n'
      end if
      do 15 i = 1, m
      temp = 0.
      do 12 j = 1, n
   12 temp = temp + (a(i,j) ** 2)
   15 import(i) = temp * 1000.
c--FIND LENGTH OF HYPO ADJ VECTOR IN KM
c 47 "hysol.for"
*      end if
c 50 "hysol.for"
      rr = 0.
      do 25 i = 2, n
   25 rr = rr + (y(i) ** 2)
c--SKIP THE REMAINING CALCS IF THEY ARE NOT NEEDED FOR FINAL OUTPUT
c 53 "hysol.for"
      rr = sqrt(rr)
c--CALCULATE COVARIANCE MATRIX AS SIGMA**2 * V * EIGVAL**-2 * VT
c--ESTIMATED ARRIVAL TIME ERROR
c 56 "hysol.for"
      if ((.not. done) .and. (iprloc .lt. 1)) goto 110
c 59 "hysol.for"
      sigsq = (rderr ** 2) + (ercof * (rmswt ** 2))
      temp = eigtol ** 2
      do 52 i = 1, 4
      do 50 j = 1, i
      covar(i,j) = 0.
      if ((i .gt. n) .or. (j .gt. n)) then
      if (i .eq. j) covar(i,j) = 999.
      goto 50
      end if
      if (pdebug) then
        print*, 'hypoinv 2.11.7\n'
      end if
      do 45 l = 1, n
   45 covar(i,j) = covar(i,j) + ((v(i,l) * v(j,l)) / ((eigval(l) ** 2)
     & + temp))
c 70 "hysol.for"
      covar(i,j) = sigsq * covar(i,j)
   50 covar(j,i) = covar(i,j)
c--EVALUATE THE HYPOCENTER ERROR ELLIPSE BY DIAGONALIZING
c--THE SPATIAL PART OF THE COVARIANCE MATRIX
c--USE A AS TEMPORARY STORAGE
c 72 "hysol.for"
   52 continue
c 77 "hysol.for"
      do 57 i = 1, 3
      do 55 j = 1, 3
   55 a(i,j) = covar(i + 1,j + 1)
   57 continue
*      call hysvd(a, serr, v3, mmax, 3, 3, 3, 0, .false., .true., tsvd)
      call svd(mmax, 3, 3, 3, a, umat, v3, serr, 3)
      do 60 i = 1, 3
      serr(i) = sqrt(serr(i))
      if (serr(i) .gt. 99.) serr(i) = 99.
c--COMPUTE ERH AND ERZ AS THE LARGEST OF THE HORIZ AND VERTICAL
c--PROJECTIONS OF THE PRINCIPAL STANDARD ERRORS
c 85 "hysol.for"
   60 continue
c 89 "hysol.for"
      erh = 0.
      erz = 0.
      if (pdebug) then
        print*, 'hypoinv 2.11.8\n'
      end if
      do 65 i = 1, 3
      temp = serr(i) * sqrt((v3(1,i) ** 2) + (v3(2,i) ** 2))
      if (temp .gt. erh) erh = temp
      temp = serr(i) * abs(v3(3,i))
      if (temp .gt. erz) erz = temp
   65 continue
      if (erz .gt. 99.) erz = 99.
c--NOW CALC THE ORIENTATIONS OF THE PRINCIPAL STD ERRORS
c 98 "hysol.for"
      if (erh .gt. 99.) erh = 99.
c 101 "hysol.for"
      do 90 j = 1, 3
      iaz(j) = 0
      idip(j) = 90
      temp = sqrt((v3(1,j) ** 2) + (v3(2,j) ** 2))
      if (temp .eq. 0.) goto 90
      iaz(j) = rdeg * atan2(- v3(2,j),v3(1,j))
      idip(j) = rdeg * atan2(v3(3,j),temp)
      if (idip(j) .lt. 0) then
      idip(j) = - idip(j)
      iaz(j) = iaz(j) + 180
      end if
      if (iaz(j) .lt. 0) iaz(j) = iaz(j) + 360
   90 continue
      if (pdebug) then
        print*, 'hypoinv 2.11.9\n'
      end if
  110 continue 
      if (iprloc.ge.5) then
 9013   format('3. withu = ' l1,'\n')
        write(string,fmt=9013) withu
        print*, string
      end if
      return 
      end
