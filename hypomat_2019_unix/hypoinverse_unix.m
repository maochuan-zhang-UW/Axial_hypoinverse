function [loc,tpred,err3,err4,statout] = ...
                        hypoinverse_unix(stat,velmod,tobs,xyztr,control)
% A matlab function that calls fortran function hypoinv to locate a single 
% earthquake with the USGS HYPOINVERSE code (6/88) version
%  Usage
%   function [loc,tpred,err3,err4,statout] = ...
%                                  hypoinverse(stat,velmod,tobs,xyztr,control)
%  Inputs
%   stat - nx3-5 station location where columns are [id long lat pdelay sdelay]
%          pdelay and sdelay are optional columns and default to 0
%   velmod - nx2 or x3 layered velocity model where columns are [top depth velocity]
%   tobs - nx4 travel time observations where columns are [id pors tpick wt]
%          wt is optional column and defaults to 0
%   xyztr - Trial location either [lon lat depth] or [depth]
%   control - 60 element vector or a structure of control parameters 
%  Outputs
%   loc - 19 element structure of location information
%   tpred - nx8 travel time predictions [id pors pred wt res az theta importance];
%   err3 - 3x3 error matrix where columns are [error; azimuth; dip];
%   err4 - 5x4 error matrix where columns are [eigval eigvector[ot x y z]] 
%   statout - Same as stat except control parameter may change lon/lat units
%
% For detailed description see Word document hypoinv.doc
%
% This version does not call a mex function but rather a fortran routine in which
% input and output variables are passed via ascii files

% Check inputs
if nargin<3; error('hypoinverse_unix requires 3-5 arguments'); end
if nargin<4; xyztr=[]; end
if nargin<5; control.dum=0; end

% Check that there are enough arrival times 
if isfield(control,'minphs')
  if size(tobs,1)<control.minphs
    disp('Hypoinverse - too few arrivals')
    loc.status = 3;
    tpred=[];
    err3=[];
    err4=[];
    statout=[];
    return
  end
else
  if size(tobs,1)<4
    disp('Hypoinverse - too few arrivals')
    loc.status = 3;
    tpred=[];
    err3=[];
    err4=[];
    statout=[];
    return
  end
end
control = destructure_control(control);

% If arrival times are close to zero (not epoch times) then make
% minimum time 1 hour

if ~isempty(tobs)
  tmin = min(tobs(:,3));
  if tmin<3600
    tobs(:,3) = tobs(:,3)-tmin+3600;
  end
end

dimensions = [nargin
              size(stat,1) 
              size(stat,2) 
              size(velmod,1) 
              size(velmod,2) 
              size(tobs,1) 
              size(tobs,2)]; 
if nargin>3
  dimensions = [dimensions; size(xyztr,1); size(xyztr,2)];
end
if nargin>4
  dimensions = [dimensions; size(control,1); size(control,2)];
end

stat1 = stat(:);
velmod1 = velmod(:);
tobs1 = tobs(:);

save .hypoinv_dimensions dimensions -ascii -double
save .hypoinv_stat stat1 -ascii -double
save .hypoinv_velmod velmod1 -ascii -double
save .hypoinv_tobs tobs1 -ascii -double
if nargin>3
  xyztr1 = xyztr(:);
  save .hypoinv_xyztr xyztr1 -ascii -double
end
if nargin>4
  control1 = control(:);
  save .hypoinv_control control1 -ascii -double
end

% [loc,tpred,err3,err4,statout] = hypoinv(stat,velmod,tobs,xyztr,control);

!/Users/mczhang/Documents/GitHub/Axial-AutoLocate/hypomat_2019_unix/hypoinv_unix

load .hypoinv_loc -ascii
loc = X(:);
loc = structure_loc(loc);

if ~loc.status
  load .hypoinv_tpred -ascii
  tpred = reshape(X,dimensions(6),8);
  load .hypoinv_err3 -ascii
  err3 = reshape(X,3,3);
  load .hypoinv_err4 -ascii
  err4 = reshape(X,5,4);
  load .hypoinv_statout -ascii
  statout = reshape(X,dimensions(2),dimensions(3));
else
  tpred = [];
  err3 = [];
  err4 = [];
  statout = [];
end

if tmin<3600
    if ~isnan(tpred) %MZ changed in 02/08/2022
  tpred(:,3) = tpred(:,3)+tmin-3600; 
  loc.ot = loc.ot+tmin-3600;
    end
end

  

