function lout = structure_loc(lin)
%Converts hypoinv or hypofor loc variable to a structure
% Usage
%  lout = structure_loc(lin)
% Inputs
%  lin - 19 element loc vector
% Outputs
%  lout - loc structure

lout.status = lin(1);
lout.ot = lin(2);
lout.lon = lin(3);
lout.lat = lin(4);
lout.depth = lin(5);
lout.erh = lin(6);
lout.erz = lin(7);
lout.nwr = lin(8);
lout.rms = lin(9);
lout.itr = lin(10);
lout.dmin = lin(11);
lout.maxgap = lin(12);
lout.rmswt = lin(13);
lout.nstat = lin(14);
lout.mobs = lin(15);
lout.mp = lin(16);
lout.nwp = lin(17);
lout.ms = lin(18);
lout.nws = lin(19);
