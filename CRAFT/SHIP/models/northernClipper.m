function [xdot, U, M, D] = northernClipper(x, tau)
% northernClipper is a linear 3-DOF model for stationkeeping and
% low-speed maneuvering (U < 3 m/s). Its coefficients originate from
% full-scale trials of Northern Clipper. The model uses a length of
% 76.2 m and a mass of 6000 tonnes to dimensionalize the coefficients.
%
% [xdot, U, M, D] = northernClipper(x, tau) returns the state derivative
% xdot = A * x + B * tau, speed U = sqrt(u^2 + v^2), and optional
% 3x3 mass and damping matrices M and D for control design.
% The state is x = [x y psi u v r]' with components:
%
%   u:   surge velocity                    (m/s)     
%   v:   sway velocity                     (m/s)
%   r:   yaw velocity                      (rad/s)
%   x    position in the x-direction       (m)
%   y:   position in the y-direction       (m)
%   psi: yaw angle                         (rad)
%
% The control forces and moment are given by tau = [X, Y, N]'.
%
% Example usage:
%   [~,~,M,D] = northernClipper()      % Return the mass and damping matrices
%   [xdot,U] = northernClipper(x,tau)  % Return the state derivative and speed
%   xdot = northernClipper(x,tau)      % Return the state derivative
%
% Reference: 
%   T. I. Fossen, S. I. Sagatun and A. J. Sørensen (1996). Identification 
%   of Dynamically Positioned Ships. Journal of Control Engineering 
%   Practice CEP-4(3):369-376
%
% Author:     Thor I. Fossen
% Date:       2026-08-12
% Revisions:  

if nargin == 0, x = zeros(6,1); tau = zeros(3,1);  end 

% Normalization variables
L    =  76.2;           % Length of ship (m)
constant = mssConstants();
g = constant.g;
mass = 6000e3;          % Mass (kg)

T    = diag([1 1 1/L]);
Tinv = diag([1 1 L]);

% Model matrices
Mbis = [1.1274         0          0
             0    1.8902    -0.0744
             0   -0.0744     0.1278];

Dbis = [0.0358        0        0
             0        0.1183  -0.0124
             0       -0.0041   0.0308];
 
 
 % Check of input and state dimensions
 if (length(x)  ~= 6),error('x-vector must have dimension 6!');end
 if (length(tau) ~= 3),error('u-vector must have dimension 3!');end
 
 psi = x(3);
 R = [ cos(psi) -sin(psi) 0
       sin(psi)  cos(psi) 0
             0         0  1 ];
  
 M = mass * Tinv^2 * (T * Mbis * Tinv);
 D = mass * Tinv^2 * (sqrt(g/L) * T * Dbis * Tinv);
 
 A = [ zeros(3,3)         R
       zeros(3,3) -inv(M)*D ];
 
 B = [ zeros(3,3)
       inv(M) ];
 
 % Dimensional state derivative
 xdot = A * x + B * tau;
 
 % Speed
  U = sqrt( x(4)^2 + x(5)^2 );
 
