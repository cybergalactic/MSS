function [xdot, air] = skywalkerX8(x, ui, v_w_n, P)
% skywalkerX8 Nonlinear 6-DOF model of the Skywalker X8 flying wing.
%
%   P = skywalkerX8() returns the flight-test model parameters.
%   [xdot, air] = skywalkerX8(x, ui, v_w_n, P) evaluates the dynamics.
%
%   x = [u v w p q r xn yn zn eta eps1 eps2 eps3 Omega_p]'
%   The first six states are BODY velocities and angular rates. Attitude
%   uses a scalar-first quaternion rotating BODY vectors into NED. The
%   position [xn yn zn]' is in NED (m), and Omega_p is the propeller speed
%   (rad/s).
%
%   ui = [delta_e delta_a delta_t]' contains the effective elevator and
%   aileron angles (rad) and the applied throttle fraction [0,1]. For
%   right and left elevon angles, delta_e = (right + left)/2 and
%   delta_a = (left - right)/2. Servos and command delays can be modeled
%   upstream of these inputs.
%
%   v_w_n is the wind velocity in NED (m/s, default zero).
%   P is optional. The air output gives NED ground velocity, airspeed,
%   angle of attack, sideslip, and propeller thrust and torque.
%
%   The model is intended for flight near the identified envelope.
%
% References
%   Løw-Hansen, B., Hann, R., Gryte, K., Johansen, T. A. and Deiler, C. (2025).
%     Modeling and identification of a small fixed-wing UAV using
%     estimated aerodynamic angles. CEAS Aeronautical Journal, 16, 501–523.
%     https://doi.org/10.1007/s13272-025-00816-3
%     The model uses the airframe, propulsion, and aerodynamic data in
%     Tables 1 and 6–8, available under https://creativecommons.org/licenses/by/4.0/.
%
%   Gryte, K., Hann, R., Alam, M., Roháč, J., Johansen, T. A. and
%     Fossen, T. I. (2018). Aerodynamic modeling of the Skywalker X8
%     fixed-wing unmanned aerial vehicle. 2018 International Conference on
%     Unmanned Aircraft Systems (ICUAS), Dallas, TX, USA, pp. 826–835.
%     https://doi.org/10.1109/ICUAS.2018.8453370
%
% See also SIMskywalkerX8.

if nargin == 0
    xdot = flightParameters();
    air = [];
    return
end

if nargin < 3 || isempty(v_w_n)
    v_w_n = zeros(3,1);
end

if nargin < 4 || isempty(P)
    P = flightParameters();
end

% ------------------------------------------------------------------------------
% RELATIVE AIR VELOCITY
% ------------------------------------------------------------------------------
nu1 = x(1:3);                    % BODY linear velocity [u v w]'
nu2 = x(4:6);                    % BODY angular velocity [p q r]'
q_att = x(10:13);
R = Rquat(q_att/norm(q_att));
v_n = R * nu1;
v_a_b = nu1 - R' * v_w_n;
V_a = norm(v_a_b);
alpha = atan2(v_a_b(3), v_a_b(1));
beta = atan2(v_a_b(2), hypot(v_a_b(1), v_a_b(3)));

% ------------------------------------------------------------------------------
% PROPULSION
% ------------------------------------------------------------------------------
% Electric motor and rear propeller, Eqs. (5)–(13) and (28)–(29).
Omega_p = max(0, x(14));
n_p = Omega_p/(2*pi);           % Propeller speed (rev/s)
J = min(P.J_max, V_a/max(P.D_prop*n_p, eps));
C_T = max(0, polyval(P.C_T, J));
C_Q = polyval(P.C_Q, J);
T = P.rho * P.D_prop^4 * n_p^2 * C_T;
Q = P.rho * P.D_prop^5 * n_p^2 * C_Q;
delta_t = satlim(ui(3), 0, 1);
V_motor = P.voltage * delta_t;
Q_m = P.K_E * (V_motor - P.K_E*x(14))/P.motorResistance;
Omega_p_dot = (Q_m - Q)/P.I_prop;
M_p = -[Q + P.I_prop*Omega_p_dot; ...
    P.I_prop*Omega_p*nu2(3); -P.I_prop*Omega_p*nu2(2)];

% ------------------------------------------------------------------------------
% AERODYNAMIC FORCES AND MOMENTS
% ------------------------------------------------------------------------------
% Stability-axis lift and drag, BODY side force and moments, Eqs. (17)–(22).
% A small speed floor only regularizes the rate normalization at zero airspeed.
delta_e = ui(1); delta_a = ui(2);
nu2_star = [P.b; P.c; P.b].*nu2/(2*max(V_a, 0.1));
reg_lon = [1; alpha; nu2_star(2); delta_e];
reg_lat = [1; beta; nu2_star(1); nu2_star(3); delta_a];
C_L = P.C_L * reg_lon;
C_D = P.C_D * [1; nu2_star(2); C_T; C_L; C_L^2];
qS = 0.5 * P.rho * V_a^2 * P.S;
F_a = qS * Rzyx(0, -alpha, 0) * [-C_D; P.C_Y*reg_lat; -C_L];
M_a = qS * [P.b*(P.C_l*reg_lat); P.c*(P.C_m*reg_lon); P.b*(P.C_n*reg_lat)];

% ------------------------------------------------------------------------------
% EQUATIONS OF MOTION
% ------------------------------------------------------------------------------
F = F_a + [T; 0; 0] + P.mass*P.g*R(3,:)';
M = M_a + M_p;
xdot = [F/P.mass - cross(nu2, nu1); ...
    P.inertia \ (M - cross(nu2, P.inertia*nu2)); ...
    v_n; Tquat(q_att)*nu2; Omega_p_dot];

if nargout > 1
    air = struct('velocityNED', v_n, 'airspeed', V_a, 'alpha', alpha, ...
        'beta', beta, 'thrust', T, 'propellerTorque', Q);
end

end

% ------------------------------------------------------------------------------
% X8 PARAMETERS
% ------------------------------------------------------------------------------
function P = flightParameters()
% Flight configuration from Løw-Hansen et al. (2025), Table 1.
P.mass = 3.364;
P.inertia = [0.325 0 -0.029; 0 0.140 0; -0.029 0 0.400];
P.S = 0.75;
P.b = 2.10;
P.c = 0.36;
P.rho = 1.225;                 % Constant air density (kg/m^3)
P.g = 9.81;

% Propulsion parameters from Tables 6 and 7. Polynomial powers descend.
P.C_T = [0.0847 -0.2370 -0.0300 0.1400];
P.C_Q = [-0.0211 0.0112 0.0082];
P.D_prop = 0.3556;
P.I_prop = 3.46e-4;
P.K_E = 0.0157;
P.motorResistance = 0.017;
P.voltage = 16.0;               % Nominal voltage within the flight-test range (V)
P.J_max = 0.831;                % Limit the fit near the first zero of thrust

% Table 8 coefficients in the regressor order used above.
P.C_L = [-0.077 2.573 17.119 1.369];
P.C_D = [0.058 0.480 -0.217 -0.034 0.225];
P.C_m = [0.027 -0.274 -1.608 -0.276];
P.C_Y = [0.011 -0.285 -0.270 0.108 0.097];
P.C_l = [0.007 -0.108 -0.313 0.037 0.102];
P.C_n = [-0.00063 0.022 -0.009 -0.050 -0.007];

end
