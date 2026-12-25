function data = SIMskywalkerX8(T_final, showPlots)
% SIMskywalkerX8 simulates LOS waypoint following in a steady wind.
%
%   SIMskywalkerX8 runs for 90 s and plots the flight histories.
%   data = SIMskywalkerX8(90, false) runs without graphics.
%   Use [] for the default duration. Samples occupy rows in the returned
%   state, input, attitude and air-data histories. Angles are in radians.
%
%   The example trims the nonlinear X8 model at 18 m/s, then follows four
%   waypoints using LOS guidance with bank-angle, altitude and airspeed
%   feedback. LOSobserver smooths the course command at each turn.
%
% References
%   Løw-Hansen, B., Hann, R., Gryte, K., Johansen, T. A., and Deiler, C. (2025).
%     Modeling and identification of a small fixed-wing UAV using
%     estimated aerodynamic angles. CEAS Aeronautical Journal, 16, 501–523.
%     https://doi.org/10.1007/s13272-025-00816-3
%
%   Gryte, K., Hann, R., Alam, M., Roháč, J., Johansen, T. A., and
%     Fossen, T. I. (2018). Aerodynamic modeling of the Skywalker X8
%     fixed-wing unmanned aerial vehicle. 2018 International Conference on
%     Unmanned Aircraft Systems (ICUAS), Dallas, TX, USA, pp. 826–835.
%     https://doi.org/10.1109/ICUAS.2018.8453370
%
% See also skywalkerX8, LOSchi, LOSobserver, rk4.

clear LOSchi

if nargin < 1 || isempty(T_final)
    T_final = 90;
end
if nargin < 2 || isempty(showPlots)
    showPlots = true;
end
validateattributes(T_final, {'numeric'}, {'real','finite','scalar','nonnegative'});

% ------------------------------------------------------------------------------
% USER INPUTS
% ------------------------------------------------------------------------------
h = 0.01;                      % Integration time step (s)
V_a_d = 18;                    % Desired airspeed (m/s)
z_d = -100;                    % Desired NED Down position (m)
v_w_n = [-2; 4; 0];            % Steady wind velocity in NED (m/s)
xn0 = 0; yn0 = 65;             % Initial north and east positions (m)

wpt.pos.x = [0; 450; 750; 1150]; % North positions (m)
wpt.pos.y = [0;   0; 400;  400]; % East positions (m)
Delta_h = 85;                   % LOS look-ahead distance (m)
R_switch = 50;                  % Waypoint switching distance (m)

% ------------------------------------------------------------------------------
% STRAIGHT-AND-LEVEL TRIM
% ------------------------------------------------------------------------------
P = skywalkerX8();
[x_trim, ui_trim] = trimLevelFlight(V_a_d, P);
[phi_trim, theta_trim] = q2euler(x_trim(10:13));
x = x_trim;
x(7:9) = [xn0; yn0; z_d];
x(1:3) = x(1:3) + Rquat(x(10:13))' * v_w_n;

% ------------------------------------------------------------------------------
% CONTROL SYSTEM CONFIGURATION
% ------------------------------------------------------------------------------
Kp_chi = 1.6;    Ki_chi = 0.09;    % Course PI controller
Kp_z = 0.014;    Ki_z = 0.0007;    Kd_z = 0.055;  % Altitude PID controller
Kp_phi = 0.63;   Kd_phi = 0.055;   % Roll PD autopilot
Kp_theta = 0.50; Kd_theta = 0.10;  % Pitch PD autopilot
Kp_Va = 0.07;    Ki_Va = 0.022;    % Airspeed PI controller
K_f_chi = 0.5;                     % LOS course observer gain

phi_max = deg2rad(30);          % Maximum bank command (rad)
theta_corr_max = deg2rad(12);   % Maximum altitude correction in pitch (rad)
delta_max = deg2rad(25);        % Maximum individual elevon deflection (rad)

% Integral states and initial control input
chi_int = 0;
z_int = 0;
Va_int = 0;
ui = ui_trim;

% Time vector initialization
t = (0:h:T_final)';
if t(end) < T_final
    t(end+1,1) = T_final;
end

nTimeSteps = length(t);

% ------------------------------------------------------------------------------
% MAIN LOOP
% ------------------------------------------------------------------------------
simdata = zeros(nTimeSteps, 27);  % Preallocate the simulation data

for i = 1:nTimeSteps

    % Measurements
    [~, air] = skywalkerX8(x, ui, v_w_n, P);
    [phi, theta, psi] = q2euler(x(10:13));
    xn = x(7); yn = x(8); zn = x(9);
    p = x(4); q = x(5);
    v_n = air.velocityNED;
    V_a = air.airspeed;
    chi = atan2(v_n(2), v_n(1));

    % Guidance and control system
    [chi_ref, y_e] = LOSchi(xn, yn, Delta_h, R_switch, wpt);
    if i == 1
        chi_d = chi;
        omega_chi_d = 0;
    end
    e_chi = ssa(chi_d - chi);
    e_z = zn - z_d;
    e_Va = V_a_d - V_a;

    phi_d = sat(phi_trim + Kp_chi*e_chi + Ki_chi*chi_int, phi_max);
    theta_corr = Kp_z*e_z + Kd_z*v_n(3) + Ki_z*z_int;
    theta_bank = theta_trim * (1/cos(sat(phi, phi_max)) - 1);
    theta_d = theta_trim + theta_bank + sat(theta_corr, theta_corr_max);
    delta_e = ui_trim(1) + Kp_theta*(theta-theta_d) + Kd_theta*q;
    delta_a = ui_trim(2) + Kp_phi*(phi_d-phi) - Kd_phi*p;
    delta_elv = sat([delta_e-delta_a; delta_e+delta_a], delta_max);
    delta_e = (delta_elv(1) + delta_elv(2))/2;
    delta_a = (delta_elv(2) - delta_elv(1))/2;
    delta_t = satlim(ui_trim(3) + Kp_Va*e_Va + Ki_Va*Va_int, 0, 1);
    ui = [delta_e; delta_a; delta_t];

    % Store states, inputs, attitude, guidance and air data.
    simdata(i,:) = [x', ui', phi, theta, psi, chi, chi_d, y_e, ...
        V_a, air.alpha, air.beta, chi_ref];
    if i == nTimeSteps
        break
    end

    h_i = t(i+1) - t(i);
    % Propagate the course reference model (k+1).
    [chi_d, omega_chi_d] = LOSobserver(chi_d, omega_chi_d, chi_ref, h_i, K_f_chi);

    % RK4 method x(k+1) and Euler updates for the integral states.
    x = rk4(@skywalkerX8, h_i, x, ui, v_w_n, P);
    x(10:13) = x(10:13)/norm(x(10:13));
    chi_int = sat(chi_int + h_i*e_chi, 1.5);
    z_int = sat(z_int + h_i*e_z, 60);
    Va_int = sat(Va_int + h_i*e_Va, 12);
end

% ------------------------------------------------------------------------------
% SIMULATION DATA
% ------------------------------------------------------------------------------
data.time = t;
data.state = simdata(:,1:14);
data.input = simdata(:,15:17);
data.euler = simdata(:,18:20);
data.course = simdata(:,21);
data.courseReference = simdata(:,22);
data.crossTrackError = simdata(:,23);
data.airspeed = simdata(:,24);
data.alpha = simdata(:,25);
data.beta = simdata(:,26);
data.courseCommand = simdata(:,27);
data.airspeedReference = V_a_d;
data.altitudeReference = -z_d;
data.windNED = v_w_n;
data.trim = struct('state', x_trim, 'input', ui_trim);
data.waypointsNE = [wpt.pos.x wpt.pos.y];

if showPlots
    plotFlight(data);
end

end

% ------------------------------------------------------------------------------
% TRIM FUNCTIONS
% ------------------------------------------------------------------------------
function [x, ui] = trimLevelFlight(V_a, P)
% Solve for bank, pitch, course and controls at a fixed horizontal airspeed.
% The final unknown is propeller speed scaled by 1000 for the solver.
initial = [-0.01; 0.16; 0.02; -0.06; -0.04; 0.44; 0.40];
options = optimset('Display', 'off', 'TolX', 1e-10, 'TolFun', 1e-14, ...
    'MaxIter', 3000, 'MaxFunEvals', 6000);
[z, cost] = fminsearch(@(z) trimResidual(z, V_a, P), initial, options);
if cost > 1e-10 || ~isfinite(cost) || z(6) <= 0 || z(6) >= 1
    error('SIMskywalkerX8:TrimFailed', 'Could not trim level flight at %.1f m/s.', V_a);
end
[~, x, ui] = trimResidual(z, V_a, P);
end

function [cost, x, ui] = trimResidual(z, V_a, P)
q_att = euler2q(z(1), z(2), 0);
v_n = V_a*[cos(z(3)); sin(z(3)); 0];
x = [Rquat(q_att)'*v_n; zeros(6,1); q_att; 1000*z(7)];
ui = z(4:6);
xdot = skywalkerX8(x, ui, [], P);
residual = [xdot(1:6); xdot(14)/1000];
cost = residual'*residual;

end

% ------------------------------------------------------------------------------
% PLOTS
% ------------------------------------------------------------------------------
function plotFlight(data)
t = data.time;
xn = data.state(:,7); yn = data.state(:,8); zn = data.state(:,9);
chi = data.course;
chi_d = data.courseReference;
chi_ref = data.courseCommand;
psi = data.euler(:,3);
figure('Name','Skywalker X8 flight','NumberTitle','off');

subplot(2,3,1);
plot(data.waypointsNE(:,2), data.waypointsNE(:,1), '--ok', ...
    yn, xn, 'b', 'LineWidth',1.4);
xlabel('East (m)'); ylabel('North (m)'); grid on; axis equal;
legend('Reference path','Flight path','Location','northeast');

subplot(2,3,2);
plot(t, data.crossTrackError, 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('Cross-track error (m)'); grid on;

subplot(2,3,3);
plot(t, rad2deg(chi_ref), '-.', 'Color',[0.5 0.5 0.5], 'LineWidth',1.2);
hold on;
plot(t, rad2deg(chi_d), '--k', t, rad2deg(chi), 'b', ...
    t, rad2deg(psi), ':r', 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('Angle (deg)'); grid on;
legend('LOS command','Filtered course','Ground course','Heading','Location','northeast');

subplot(2,3,4);
plot(t, data.altitudeReference*ones(size(t)), '--k', t, -zn, ...
    'b', 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('Altitude (m)'); grid on;

subplot(2,3,5);
plot(t, data.airspeedReference*ones(size(t)), '--k', t, data.airspeed, ...
    'b', 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('Airspeed (m/s)'); grid on;

subplot(2,3,6);
plot(t, rad2deg(data.euler(:,1:2)), 'LineWidth',1.4);
xlabel('Time (s)'); ylabel('Attitude (deg)'); grid on;
legend('Roll','Pitch','Location','northeast');

end
