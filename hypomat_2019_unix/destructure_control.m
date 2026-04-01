function cout=destructure_control(cin);
% function to set the control variable for hypoforward and hypoinverse functions
% which in turn call the hypoinv and hypofor mex functions
%  Usage 
%   cout = destructure_control(cin)
%  Inputs
%   cin - Either a 60 element vector with -999 for default values or a structure
%         with the field names of the different control variables
%  Outputs
%   cout - 60 element control vector

% Default values
ixyin = 0;
ixyout = 0;
iprctrl = 0;
iprstat = 0;
iprvel = 0;
iprphase = 0;
iprloc = 0;
iprlast = 0;
iprfor = 0;
ijunk = 0;
itrlim = 10;
itrdis = 4;
itrres = 4;
idlytype =0;
minsta = 3;
inomexerr = 0;
minphs = 3;
iwtno = 0;
iwtyes = 0;
rlat0=0.0;
rlon0=0.0;
ztrdflt =3.0;
rderr = .05;
swt = 0.333;
pos = 1.7;
datum = 0.0;
vstatic = 4.0;
ercof = 1.;
dquit = .01;
drqt = .001;
dxfix = 4.;
dzmax = 5.;
dzair = .5;  
damp = .9; 
eigtol = .01;
rback = .02;
bacfac = .6;
discut = 50.;
disw1 = 1.;
disw2 = 3.;
rmscut = .16;
rmsw1 = 1.;
rmsw2 = 3.;
rnetmax = 100.;
tnetmax = 20.;

if isstruct(cin)
  cout = ones(60,1)*-999;
  string = fieldnames(cin);
  for i = 1:length(string);
    eval([string{i} ' = cin.' string{i} ';'])
  end
else
  cout = cin;
end

if cout(1)==-999; cout(1) = ixyin; end;
if cout(2)==-999; cout(2) = ixyout; end;
if cout(3)==-999; cout(3) = iprctrl; end;
if cout(4)==-999; cout(4) = iprstat; end;
if cout(5)==-999; cout(5) = iprvel; end;
if cout(6)==-999; cout(6) = iprphase; end;
if cout(7)==-999; cout(7) = iprloc; end;
if cout(8)==-999; cout(8) = iprlast; end;
if cout(9)==-999; cout(9) = iprfor; end;
if cout(10)==-999; cout(10) = ijunk; end;
if cout(11)==-999; cout(11) = itrlim; end;
if cout(12)==-999; cout(12) = itrdis; end;
if cout(13)==-999; cout(13) = itrres; end;
if cout(14)==-999; cout(14) = idlytype; end;
if cout(15)==-999; cout(15) = minsta; end;
if cout(16)==-999; cout(16) = inomexerr; end;
if cout(17)==-999; cout(17) = minphs; end;
if cout(18)==-999; cout(18) = iwtno; end;
if cout(19)==-999; cout(19) = iwtyes; end;
if cout(31)==-999; cout(31) = rlon0; end;
if cout(32)==-999; cout(32) = rlat0; end;
if cout(33)==-999; cout(33) = ztrdflt; end;
if cout(34)==-999; cout(34) = rderr; end;
if cout(35)==-999; cout(35) = swt; end;
if cout(36)==-999; cout(36) = pos; end;
if cout(37)==-999; cout(37) = datum; end;
if cout(38)==-999; cout(38) = vstatic; end;
if cout(39)==-999; cout(39) = ercof; end;
if cout(40)==-999; cout(40) = dquit; end;
if cout(41)==-999; cout(41) = drqt; end;
if cout(42)==-999; cout(42) = dxfix; end;
if cout(43)==-999; cout(43) = dzmax; end;
if cout(44)==-999; cout(44) = dzair; end;
if cout(45)==-999; cout(45) = damp; end;
if cout(46)==-999; cout(46) = eigtol; end;
if cout(47)==-999; cout(47) = rback; end;
if cout(48)==-999; cout(48) = bacfac; end;
if cout(49)==-999; cout(49) = discut; end;
if cout(50)==-999; cout(50) = disw1; end;
if cout(51)==-999; cout(51) = disw2; end;
if cout(52)==-999; cout(52) = rmscut; end;
if cout(53)==-999; cout(53) = rmsw1; end;
if cout(54)==-999; cout(54) = rmsw2; end;
if cout(55)==-999; cout(55) = rnetmax; end;
if cout(56)==-999; cout(56) = tnetmax; end;


