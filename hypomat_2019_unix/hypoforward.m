function [loc,tpred,err3,err4,statout,deriv] = ...
                        hypoforward(stat,velmod,tobs,xyztr,control)
% A matlab function that calls mex function hypoinv to forward model travel 
% times for a single earthquake with the USGS HYPOINVERSE code (6/88) version
%  Usage
%   loc,tpred,err3,err4,statout,deriv] = ...
%                        hypoforward(stat,velmod,tobs,xyztr,control)
%  Inputs
%   stat - nx4 station location where columns are [id long lat delay]
%          pdelay and sdelay are optional columns and default to 0
%   velmod - nx2 layered velocity model where columns are [top depth velocity]
%   tobs - nx4 travel time observations where columns are [id pors tpick wt]
%          wt is not used and is an optional column
%          tpick is not used but is a required column for consistency with
%          hypoinverse
%   xyztr - Trial location of [lon lat depth]
%   control - 60 element vector or a structure of control parameters (OPTIONAL) 
%  Outputs 
%   NOTE: For consistency these are the first 5 are the same as for 
%         hypoinverse.m although only tpred will generally be meaningful
%   loc - 19 element structure of location information
%   tpred - nx7 travel time predictions [id pors pred wt res az theta];
%   err3 - 3x3 error matrix where columns are [error; azimuth; dip];
%   err4 - 5x4 error matrix where columns are [eigval eigvector[ot x y z]] 
%   statout - Same as stat except control parameter may change lon/lat units
%   deriv - nx4 sensitivity matrix for hypocenter [dt/dx dt/dy dt/dz dt/dt] 
%
% For detailed description see Word document hypoinv.doc

if nargin<4; xyztr=[]; end
if nargin<5; control.dum=0; end;
control = destructure_control(control);

[loc,tpred,err3,err4,statout,deriv] = hypofor(stat,velmod,tobs,xyztr,control);
loc = structure_loc(loc);

