% Script to make hypomat_unix 

% Check we are in the correct directory
if ~exist('HYPCOM.')
  error('MAKE_HYPOMAT must be run from the directory in which it resides')
end

% Forward
%!/usr/local/gfortran/bin/gfortran -largeArrayDims -o hypoinv_unix hypoinv_test.f hybda.f hyloc.f hylst.f hypoinput.f hysol_newsvd.f svd.f hytrh.f prctrl.f prstat.f prvel.f epoch2moda.f moda2epoch.f
%!/usr/local/gfortran/bin/gfortran -o hypoinv_unix hypoinv_unix.f hybda.f hyloc.f hylst.f hypoinput.f hysol_newsvd.f svd.f hytrh.f prctrl.f prstat.f prvel.f epoch2moda.f moda2epoch.f
!/usr/local/bin/gcc -o hypoinv_unix hypoinv_unix.f hybda.f hyloc.f hylst.f hypoinput.f hysol_newsvd.f svd.f hytrh.f prctrl.f prstat.f prvel.f epoch2moda.f moda2epoch.f

%mex -v -largeArrayDims hypofor.F hybda.f hyloc.f hylst.f hypoinput.f hysol_newsvd.f svd.f hytrh.f prctrl.f prstat.f prvel.f epoch2moda.f moda2epoch.f
