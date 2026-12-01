function d = eelumeDrag(nu,rho,l,r,Cd1,Cd4,Cdc)
% d = eelumeDrag(nu,rho,l,r,Cd1,Cd4,Cdc) computes cylindrical-link drag
% using surge, roll and cross-flow coefficients Cd1, Cd4 and Cdc. The
% frame origin is at the end of the cylinder, with x pointing into it.
%
% Author:     Henrik M. Schmidt-Didlaukies
% Date:       2024-08-14
% Revisions:

x = linspace(0,l,10)';
d = zeros(6,1);

d(1) = -0.5*rho*pi*r^2*Cd1*abs(nu(1))*nu(1);
d(4) = -0.5*rho*pi*r^4*l*Cd4*abs(nu(4))*nu(4);

v = nu(2) + x*nu(6);
w = nu(3) - x*nu(5);
crossFlow = hypot(v,w) .* [v, w, -x.*w, x.*v];
d([2 3 5 6]) = -rho*r*Cdc*trapz(x,crossFlow,1)';
end
