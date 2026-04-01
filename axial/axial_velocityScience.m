function velmod = axial_velocityScience
% Creates the 1-D hypoinverse velocity model used for Science paper
% 
% This is choice 2 in axial_1dVelocity.m
% 
%     Vp based on averaging Arnulf et al 
%     Vp/Vs = 2.5 for Vp = 2 km/s; 2 for Vp = 4.5 km/s; and 1.72 for Vp > 5 km/s
%
% Outputs
%   VELMOD - Velocity model with 3 columns
%                column 1 - depth to top of layer
%                column 2 - Vp (km/s)
%                column 3 - Vp (km/s)

moho = 7.6;
vcrust = 7.2;
vmantle = 8.0;

load /Users/mczhang/Documents/GitHub/Axial-AutoLocate/axial/AX3D_2L_1_14_average_1D_velocity_profile_caldera.zv
vp = AX3D_2L_1_14_average_1D_velocity_profile_caldera(:,2);
z = AX3D_2L_1_14_average_1D_velocity_profile_caldera(:,1);
vpIn = vp; zIn = z;

i1 = find(z==1.4);
i2 = find(z==2.7);
vp(i1:i2) = linspace(vp(i1),vp(i2),i2-i1+1)';

z = [z; [max(z)+0.05:0.05:7.5]'];
vp =[vp(1:end-6); linspace(vp(end-5),vcrust,length(z)-length(vp)+6)'];
vp(end) = vmantle;
z = [z; 10];
vp = [vp; vp(end)];

velmod = (0:0.2:moho)';
velmod(:,2) = (interp1(z,vp,velmod(:,1)+0.05) + interp1(z,vp,velmod(:,1)+0.15))/2;
vptab = [2 4.5 5 10];
vpvstab = [2.5 2 1.72 1.72];

velmod(:,3) = interp1(vptab,vpvstab,velmod(:,2));
velmod(:,3) = velmod(:,2)./velmod(:,3);
