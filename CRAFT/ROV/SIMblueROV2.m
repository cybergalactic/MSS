function SIMblueROV2()
% SIMblueROV2 simulates BlueROV2 with gradient-based depth control and
% horizontal ALOS waypoint following in an ocean current and directional waves.
% The controllers command body-fixed heave force and yaw moment. A constant
% surge force drives the vehicle along the path.
%
% SIMblueROV2 plots depth and heading tracking, the North-East path, body
% velocities, Euler angles, and total wave loads. It also displays a vehicle
% photograph and the main particulars.
% Each row of simdata stores:
%   [z_ref z_d psi_d y_e x' tau' tau_wave1' tau_wave2']
% The first two columns store the linear depth schedule and the eased depth
% setpoint. The 12-state x and 6-DOF loads use the order given by blueROV2.
%
% Reference:
%   T. I. Fossen (2023). An Adaptive Line-of-Sight (ALOS) Guidance Law for
%   Path Following of Aircraft and Marine Craft. IEEE Transactions on
%   Control Systems Technology, 31(6), 2887-2894.
%
% Author:    Thor I. Fossen
% Date:      2026-12-02

clear ALOSpsi;

% ------------------------------------------------------------------------------
% USER INPUTS
% ------------------------------------------------------------------------------
h = 0.05;                            % Sampling time (s)
T_final = 250;                       % Final simulation time (s)
tau1 = 0.9;                          % Constant surge force (N)

wpt.pos.x = [0  0   9  16  16];      % North waypoints (m)
wpt.pos.y = [0  9  19  19   0];      % East waypoints (m)
depthTime = [0 20 105 150 220];      % Depth command breakpoints (s)
depthCommand = [1.4 1.4 6 6 2.3];    % Shallow, descend, hold, and ascend (m)
depthBlendTime = 6;                   % Positive depth-rate blend duration (s)

Vc = 0.06;                           % Horizontal current speed (m/s)
betaVc = deg2rad(30);                % Current direction in NED (rad)
vD_c = 0.02;                         % Vertical current velocity, down (m/s)

environment.Hs = 0.20;               % Significant wave height (m)
environment.w0 = 3;                  % Wave peak and PM weighting parameter (rad/s)
environment.beta_wave = deg2rad(75); % Mean wave direction in NED (rad)
environment.spectrumType = 'JONSWAP';
environment.spreadingFlag = true;
environment.numFreqIntervals = 100;
environment.numDirections = 24;
RAO_update_period = 0.1;             % Wave load update interval (s)

% ------------------------------------------------------------------------------
% MODEL AND ENVIRONMENT INITIALIZATION
% ------------------------------------------------------------------------------
psi = atan2(wpt.pos.y(2) - wpt.pos.y(1), wpt.pos.x(2) - wpt.pos.x(1));
x = [0.2; zeros(5,1); wpt.pos.x(1); wpt.pos.y(1); depthCommand(1); 0; 0; psi];
[~, vessel] = blueROV2(x, zeros(6,1), Vc, betaVc, vD_c, environment.w0);

rng(1); % Reproducible wave realization
[environment, waveModel] = waveInitialization(vessel, environment);
RAO_update_steps = max(1, round(RAO_update_period / h));
Vtotal = hypot(Vc, vD_c);
gammaVc = atan2(vD_c, Vc);

% ------------------------------------------------------------------------------
% CONTROL SYSTEM CONFIGURATION
% ------------------------------------------------------------------------------
w_d = 0;
z_int = 0;
Kp_z = 0.09;                        % Depth error gain (1/s)
T_z = 60;                           % Depth integral time constant (s)
k_grad = 1.2;                       % Heave reference gradient gain (1/s)
Kp_w = 2.0 * vessel.M(3,3);         % Heave velocity feedback (N s/m)
netBuoyancy = vessel.main.g * (vessel.main.rho * vessel.main.nabla - vessel.main.m);

Delta_h = 3;                        % ALOS look-ahead distance (m)
gamma_h = 0.025;                    % ALOS adaptive gain
R_switch = 1.5;                     % Waypoint switching distance (m)
K_f = 0.4;                          % LOS observer gain
r_max = deg2rad(30);                % Desired yaw rate limit (rad/s)
psi_d = psi;
r_d = 0;
psi_int = 0;
wn_psi = 2.5;                       % Heading natural frequency (rad/s)
zeta_psi = 1.0;                     % Heading damping ratio
Kp_psi = vessel.M(6,6) * wn_psi^2;
Kd_psi = vessel.M(6,6) * 2 * zeta_psi * wn_psi;
Ki_psi = 0.08 * Kp_psi * wn_psi;

% ------------------------------------------------------------------------------
% MAIN LOOP
% ------------------------------------------------------------------------------
t = (0:h:T_final)';
nTimeSteps = length(t);
z_ref = interp1(depthTime, depthCommand, ...
    min(max(t, depthTime(1)), depthTime(end)), 'linear');
[z_d, zdot_d] = depthReference(t, depthTime, depthCommand, depthBlendTime);
simdata = zeros(nTimeSteps, 34);

for i = 1:nTimeSteps
    nu = x(1:6);
    eta = x(7:12);
    phi = eta(4); theta = eta(5); psi = eta(6);
    R = Rzyx(phi, theta, psi);

    % Gradient depth loop. For sigma = 0, the commanded heave rate gives
    % the desired NED depth rate alpha_z, including surge and sway effects.
    e_z = eta(3) - z_d(i);
    alpha_z = zdot_d(i) - Kp_z * (e_z + z_int / T_z);
    sigma = R(3,:) * [nu(1:2); w_d] - alpha_z;
    gradJ = sigma * R(3,3); % d(0.5 * sigma^2)/dw_d

    % Direct heave force with buoyancy and linear damping feedforward.
    nu_c = oceanCurrents(Vtotal, betaVc, gammaVc, eta(4:6), nu(4:6));
    tau3 = netBuoyancy * R(3,3) + vessel.D(3,3) * (w_d - nu_c(3)) ...
        + Kp_w * (w_d - nu(3));

    % ALOS heading command, filtered desired yaw rate, and PID yaw moment.
    [psi_ref, y_e] = ALOSpsi(eta(1), eta(2), Delta_h, gamma_h, h, R_switch, wpt);
    e_psi = ssa(psi - psi_d);
    tau6 = -Kp_psi * e_psi - Kd_psi * (nu(6) - r_d) - Ki_psi * psi_int;
    tau = [tau1; 0; tau3; 0; 0; tau6];

    % Evaluate first-order and mean wave-drift loads at the vehicle depth.
    if mod(i-1, RAO_update_steps) == 0
        % Forward component of horizontal velocity over ground for encounter phase.
        U = [cos(psi), sin(psi)] * R(1:2,:) * nu(1:3);
        [tau_wave1, ~, waveModel] = waveForceRAO( ...
            t(i), waveModel, U, psi, environment.beta_wave, eta(3));
        tau_wave2 = waveDriftRAO(waveModel, psi, environment.beta_wave, eta(3));
    end

    simdata(i,:) = [z_ref(i) z_d(i) psi_d y_e x' tau' tau_wave1' tau_wave2'];
    if i == nTimeSteps
        break;
    end

    tau_ext = tau + tau_wave1 + tau_wave2;
    x = rk4(@blueROV2, h, x, tau_ext, Vc, betaVc, vD_c, environment.w0);

    % Euler propagation of the reference and controller states.
    z_int = z_int + h * e_z;
    w_d = w_d - h * k_grad * gradJ;
    [psi_d, r_d] = LOSobserver(psi_d, r_d, psi_ref, h, K_f);
    r_d = sat(r_d, r_max);
    psi_int = psi_int + h * e_psi;
end

% ------------------------------------------------------------------------------
% PLOTS
% ------------------------------------------------------------------------------
eta = simdata(:,11:16);

figure(1); clf;
set(gcf, 'Name', 'BlueROV2 Depth and Path Following', 'NumberTitle', 'off', ...
    'Position', [100 100 900 420]);
subplot(1,2,1);
plot(t, eta(:,3), 'LineWidth', 1.5);
hold on;
plot(t, simdata(:,2), '--', 'LineWidth', 1.5);
hold off;
set(gca, 'YDir', 'reverse');
xlabel('Time (s)');
ylabel('Depth (m)');
legend('Actual depth', 'Depth setpoint');
grid on;

subplot(1,2,2);
plot(eta(:,2), eta(:,1), 'LineWidth', 1.5);
hold on;
plot(wpt.pos.y, wpt.pos.x, 'ro--', 'LineWidth', 1.5);
hold off;
xlabel('East (m)');
ylabel('North (m)');
legend('Actual path', 'Waypoint path');
axis equal;
grid on;

% Generalized body velocities and total environmental wave loads.
nu = simdata(:,5:10);
plotComponents(3, 'BlueROV2 Body Velocities', t, ...
    [nu(:,1:3), rad2deg(nu(:,4:6))], ...
    {'Surge u (m/s)', 'Sway v (m/s)', 'Heave w (m/s)', ...
     'Roll rate p (deg/s)', 'Pitch rate q (deg/s)', 'Yaw rate r (deg/s)'});

% Euler angles and the filtered ALOS heading setpoint.
angles = rad2deg(eta(:,4:6));
figure(4); clf;
set(gcf, 'Name', 'BlueROV2 Euler Angles and Heading Tracking', ...
    'NumberTitle', 'off', 'Position', [100 100 780 540]);
subplot(3,1,1);
plot(t, angles(:,1), 'LineWidth', 1.5);
ylabel('Roll (deg)');
grid on;
subplot(3,1,2);
plot(t, angles(:,2), 'LineWidth', 1.5);
ylabel('Pitch (deg)');
grid on;
subplot(3,1,3);
plot(t, angles(:,3), t, rad2deg(simdata(:,3)), '--', 'LineWidth', 1.5);
ylabel('Heading (deg)');
xlabel('Time (s)');
legend('Actual heading', 'Desired ALOS heading');
grid on;

tau_wave = simdata(:,23:28) + simdata(:,29:34);
plotComponents(5, 'BlueROV2 Total Wave Loads', t, tau_wave, ...
    {'Surge force (N)', 'Sway force (N)', 'Heave force (N)', ...
     'Roll moment (N m)', 'Pitch moment (N m)', 'Yaw moment (N m)'});

vehicleData = { ...
    'Length', sprintf('%.3f m', vessel.main.Lpp), ...
    'Width', sprintf('%.3f m', vessel.main.B), ...
    'Height', sprintf('%.3f m', vessel.main.T), ...
    'Mass', sprintf('%.1f kg', vessel.main.m), ...
    'Net buoyancy', sprintf('%.2f N upward', netBuoyancy), ...
    'Wave RAO reference depth', sprintf('%.1f m', vessel.main.submergenceDepth), ...
    'Hydrodynamic model', 'MSS-Capytaine', ...
    'Photo credit', 'Blue Robotics'};
displayVehicleData('BlueROV2', vehicleData, 'BlueROV2-Iso.png', 2, true);

end

function [z, zdot] = depthReference(t, depthTime, depthCommand, blendTime)
% Integrate a trapezoidal depth-rate profile on each interval.
z = depthCommand(1) * ones(size(t));
zdot = zeros(size(t));
for j = 1:numel(depthTime)-1
    duration = depthTime(j+1) - depthTime(j);
    blend = min(blendTime, duration/2);
    speed = (depthCommand(j+1) - depthCommand(j)) / (duration - blend);
    elapsed = min(max(t - depthTime(j), 0), duration);

    rampUp = min(elapsed, blend);
    cruise = min(max(elapsed - blend, 0), duration - 2*blend);
    remainingRamp = min(duration - elapsed, blend);
    z = z + speed * (cruise + (rampUp.^2 + blend^2 - remainingRamp.^2) / (2*blend));
    zdot = zdot + speed * min(rampUp, remainingRamp) / blend;
end
end

function plotComponents(figNo, figureName, t, signals, labels)
% Put translational components on the left and rotational ones on the right.
figure(figNo); clf;
set(gcf, 'Name', figureName, 'NumberTitle', 'off', ...
    'Position', [100 100 900 560]);
panels = [1 3 5 2 4 6];
for dof = 1:6
    subplot(3,2,panels(dof));
    plot(t, signals(:,dof), 'LineWidth', 1.5);
    ylabel(labels{dof});
    if panels(dof) >= 5
        xlabel('Time (s)');
    end
    grid on;
end

end
