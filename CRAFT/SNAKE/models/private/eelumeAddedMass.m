function M_A = eelumeAddedMass(rho,l,r,Ca1,Ca4,Cac)
% M_A = eelumeAddedMass(rho,l,r,Ca1,Ca4,Cac) computes the 6x6 added mass matrix
% based on the cross-sectional added mass coefficient Cac, in addition to
% surge and roll added mass coefficients Ca1 and Ca4. Note that this
% function assumes that the reference frame is placed at the end of the
% cylinder with the x-axis pointing into it.
%
% Author:     Henrik M. Schmidt-Didlaukies
% Date:       2024-08-14
% Revisions:


M_A = zeros(6);
k = rho*pi*r^2;
M_A(1,1) = k*Ca1*l;
M_A(2,2) = k*Cac*l;
M_A(3,3) = k*Cac*l;
M_A(4,4) = k*Ca4*r^2*l;
M_A(5,5) = k*Cac*l^3/3;
M_A(6,6) = k*Cac*l^3/3;
M_A(3,5) = -0.5*k*Cac*l^2;
M_A(5,3) = -0.5*k*Cac*l^2;
M_A(2,6) =  0.5*k*Cac*l^2;
M_A(6,2) =  0.5*k*Cac*l^2;

end
