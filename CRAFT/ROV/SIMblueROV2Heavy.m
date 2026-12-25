function SIMblueROV2Heavy()
% SIMblueROV2Heavy simulates BlueROV2 Heavy with gradient-based depth control and
% horizontal ALOS waypoint following in an ocean current and directional waves.
% The controllers command body-fixed heave force and roll, pitch, and yaw
% moments. A constant surge force drives the vehicle along the path. The wrench is
% allocated to eight T200 thrusters using a minimum-norm right inverse.
% The command is [X_d 0 Z_d K_d M_d N_d]' in [X Y Z K M N] order. The
% allocator uses all six axes. Roll and pitch PD feedback keeps the vehicle
% level during the dive and ascent. The full wrench is achieved before
% individual thruster saturation.
%
% SIMblueROV2Heavy plots depth and heading tracking, the North-East path, body
% velocities, Euler angles, total wave loads, and commanded and applied
% thruster speeds. It also displays a vehicle photograph and particulars.
% The six figures are arranged in two rows across the screen.
% Each row of simdata stores:
%   [z_ref z_d psi_d y_e x' tau_cmd' tau_wave1' tau_wave2' rpm_cmd' rpm']
% The first two columns store the linear depth schedule and the eased depth
% setpoint. The 12-state x and 6-DOF loads use the order given by blueROV2Heavy.
%
% References:
%   M. Skaldebo, H. B. Amundsen, B. Su, and E. Kelasidi (2023). Modeling of
%   Remotely Operated Vehicle (ROV) Operations for Aquaculture. IEEE ICMA,
%   pp. 705-712. https://doi.org/10.1109/ICMA57826.2023.10215600
%   T. I. Fossen (2023). An Adaptive Line-of-Sight (ALOS) Guidance Law for
%   Path Following of Aircraft and Marine Craft. IEEE Transactions on
%   Control Systems Technology, 31(6), 2887-2894.
%
% Author:    Thor I. Fossen
% Date:      2026-12-03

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
depthBlendTime = 6;                  % Positive depth-rate blend duration (s)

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
[~, vessel, B] = blueROV2Heavy(x, zeros(6,1), Vc, betaVc, vD_c, environment.w0);

rng(1); % Reproducible wave realization
[environment, waveModel] = waveInitialization(vessel, environment);
RAO_update_steps = max(1, round(RAO_update_period / h));
Vr = hypot(Vc, vD_c); % Relative speed
gammaVc = atan2(vD_c, Vc); 

% ------------------------------------------------------------------------------
% UNCONSTRAINED THRUST ALLOCATION
% ------------------------------------------------------------------------------
allocationAxes = 1:6;              % Surge, sway, heave, roll, pitch, and yaw
nThrusters = size(B,2);            % Four horizontal and four vertical thrusters
B_c = B(allocationAxes,:);
B_inv = B_c' * invQR(B_c * B_c');   % Equal weights on individual thrusts

% Blue Robotics T200 16 V bollard-pull data, September 2019.
% https://cad.bluerobotics.com/T200-Public-Performance-Data-10-20V-September-2019.xlsx
k_pos = 0.01466;                    % Forward thrust coefficient (N/(rev/s)^2)
k_neg = 0.01169;                    % Reverse thrust coefficient (N/(rev/s)^2)
rpm_min = -3464.7;                  % Measured reverse speed limit (rpm)
rpm_max = 3533.4;                   % Measured forward speed limit (rpm)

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

% The Heavy configuration can regulate roll and pitch independently.
wn_attitude = 2.5;                 % Roll/pitch feedback frequency (rad/s)
zeta_attitude = 1.0;               % Roll/pitch feedback damping ratio
Kp_phi = vessel.M(4,4) * wn_attitude^2;
Kd_phi = vessel.M(4,4) * 2 * zeta_attitude * wn_attitude;
Kp_theta = vessel.M(5,5) * wn_attitude^2;
Kd_theta = vessel.M(5,5) * 2 * zeta_attitude * wn_attitude;

% ------------------------------------------------------------------------------
% MAIN LOOP
% ------------------------------------------------------------------------------
t = (0:h:T_final)';
nTimeSteps = length(t);
z_ref = interp1(depthTime, depthCommand, ...
    min(max(t, depthTime(1)), depthTime(end)), 'linear');
[z_d, zdot_d] = depthReference(t, depthTime, depthCommand, depthBlendTime);
simdata = zeros(nTimeSteps, 34 + 2*nThrusters);

for i = 1:nTimeSteps
    nu = x(1:6);
    eta = x(7:12);
    phi = eta(4); theta = eta(5); psi = eta(6);
    R = Rzyx(phi, theta, psi);

    % NED depth kinematics and outer-loop depth control (positive down)
    %   z_dot_pred = R(3,:) * [u; v; w_d]
    %   e_z = eta(3) - z_d(i),  sigma = z_dot_pred - alpha_z
    %   alpha_z = zdot_d(i) - Kp_z * (e_z + z_int/T_z)
    % The predicted depth rate includes the contributions from surge and sway.
    % If w = w_d and sigma = 0, e_z_dot = -Kp_z * (e_z + z_int/T_z).
    e_z = eta(3) - z_d(i);
    alpha_z = zdot_d(i) - Kp_z * (e_z + z_int / T_z);
    sigma = R(3,:) * [nu(1:2); w_d] - alpha_z;

    % Gradient descent on J = 0.5 * sigma^2 adjusts the BODY heave command.
    %   d(sigma)/d(w_d) = R(3,3)
    %   dJ/d(w_d) = sigma * R(3,3)
    gradJ = sigma * R(3,3);

    % Direct heave force with buoyancy and linear damping feedforward.
    nu_c = oceanCurrents(Vr, betaVc, gammaVc, eta(4:6), nu(4:6));
    tau3 = netBuoyancy * R(3,3) + vessel.D(3,3) * (w_d - nu_c(3)) ...
        + Kp_w * (w_d - nu(3));

    % ALOS heading command, filtered desired yaw rate, and PID yaw moment.
    [psi_ref, y_e] = ALOSpsi(eta(1), eta(2), Delta_h, gamma_h, h, R_switch, wpt);
    e_psi = ssa(psi - psi_d);
    tau6 = -Kp_psi * e_psi - Kd_psi * (nu(6) - r_d) - Ki_psi * psi_int;
    
    % Keep roll and pitch near zero while commanding zero sway force.
    tau4 = -Kp_phi * phi - Kd_phi * nu(4);
    tau5 = -Kp_theta * theta - Kd_theta * nu(5);
    tau_cmd = [tau1; 0; tau3; tau4; tau5; tau6];

    % Invert the signed quadratic thrust law, then clip each RPM command.
    thrust_cmd = B_inv * tau_cmd(allocationAxes);
    k = k_pos * ones(nThrusters,1);
    k(thrust_cmd < 0) = k_neg;
    rpm_cmd = 60 * sign(thrust_cmd) .* sqrt(abs(thrust_cmd) ./ k);
    rpm = satlim(rpm_cmd, rpm_min, rpm_max);
    n = rpm / 60;                   % Applied shaft speed (rev/s)
    tau = B * (k .* n .* abs(n));

    % Evaluate first-order and mean wave-drift loads at the vehicle depth.
    if mod(i-1, RAO_update_steps) == 0
        % Forward component of horizontal velocity over ground for encounter phase.
        U = [cos(psi), sin(psi)] * R(1:2,:) * nu(1:3);
        [tau_wave1, ~, waveModel] = waveForceRAO( ...
            t(i), waveModel, U, psi, environment.beta_wave, eta(3));
        tau_wave2 = waveDriftRAO(waveModel, psi, environment.beta_wave, eta(3));
    end

    simdata(i,:) = [z_ref(i) z_d(i) psi_d y_e x' tau_cmd' ...
        tau_wave1' tau_wave2' rpm_cmd' rpm'];

    % RK4 propagation 
    tau_ext = tau + tau_wave1 + tau_wave2;
    x = rk4(@blueROV2Heavy, h, x, tau_ext, Vc, betaVc, vD_c, environment.w0);

    % Euler propagation of the reference and controller states.
    z_int = z_int + h * e_z;          % Integrate the depth error
    w_d = w_d - h * k_grad * gradJ;  % Gradient descent on J
    [psi_d, r_d] = LOSobserver(psi_d, r_d, psi_ref, h, K_f);
    r_d = sat(r_d, r_max);
    psi_int = psi_int + h * e_psi;
end

% ------------------------------------------------------------------------------
% PLOTS
% ------------------------------------------------------------------------------
eta = simdata(:,11:16);

figure(1); clf;
set(gcf, 'Name', 'BlueROV2 Heavy Depth and Path Following', 'NumberTitle', 'off');
subplot(1,2,1);
plot(t, eta(:,3), 'LineWidth', 1.5);
hold on;
plot(t, simdata(:,2), '--', 'LineWidth', 1.5);
hold off;
set(gca, 'YDir', 'reverse');
xlabel('Time (s)');
ylabel('Depth (m)');
legend('Actual depth', 'Depth setpoint', 'Location', 'northeast');
grid on;

subplot(1,2,2);
plot(eta(:,2), eta(:,1), 'LineWidth', 1.5);
hold on;
plot(wpt.pos.y, wpt.pos.x, 'ro--', 'LineWidth', 1.5);
hold off;
xlabel('East (m)');
ylabel('North (m)');
legend('Actual path', 'Waypoint path', 'Location', 'northeast');
axis equal;
grid on;

% Generalized body velocities and total environmental wave loads.
nu = simdata(:,5:10);
plotComponents(3, 'BlueROV2 Heavy Body Velocities', t, ...
    [nu(:,1:3), rad2deg(nu(:,4:6))], ...
    {'Surge u (m/s)', 'Sway v (m/s)', 'Heave w (m/s)', ...
     'Roll rate p (deg/s)', 'Pitch rate q (deg/s)', 'Yaw rate r (deg/s)'});

% Euler angles and the filtered ALOS heading setpoint.
angles = rad2deg(eta(:,4:6));
figure(4); clf;
set(gcf, 'Name', 'BlueROV2 Heavy Euler Angles and Heading Tracking', ...
    'NumberTitle', 'off');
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
legend('Actual heading', 'Desired ALOS heading', 'Location', 'northeast');
grid on;

tau_wave = simdata(:,23:28) + simdata(:,29:34);
plotComponents(5, 'BlueROV2 Heavy Total Wave Loads', t, tau_wave, ...
    {'Surge force (N)', 'Sway force (N)', 'Heave force (N)', ...
     'Roll moment (N m)', 'Pitch moment (N m)', 'Yaw moment (N m)'});

figure(6); clf;
set(gcf, 'Name', 'BlueROV2 Heavy Thruster Speeds', 'NumberTitle', 'off');
for j = 1:nThrusters
    subplot(4,2,j);
    plot(t, simdata(:,34+nThrusters+j), t, simdata(:,34+j), '--', 'LineWidth', 1.5);
    ylabel(sprintf('Thruster %d (rpm)', j));
    if j == 1
        legend('Applied', 'Commanded', 'Location', 'northeast');
    end
    if j >= 7
        xlabel('Time (s)');
    end
    grid on;
end

vehicleData = { ...
    'Length', sprintf('%.3f m', vessel.main.Lpp), ...
    'Width', sprintf('%.3f m', vessel.main.B), ...
    'Height', sprintf('%.3f m', vessel.main.T), ...
    'Mass', sprintf('%.1f kg', vessel.main.m), ...
    'Thrusters', '8 (Heavy configuration)', ...
    'Net buoyancy', sprintf('%.2f N upward', netBuoyancy), ...
    'Wave RAO reference depth', sprintf('%.1f m', vessel.main.submergenceDepth), ...
    'Hydrodynamic model', 'MSS-Capytaine', ...
    'Photo credit', 'Blue Robotics'};
displayVehicleData('BlueROV2 Heavy', vehicleData, 'BlueROV2Heavy-Iso.jpg', 2, true);

% Tile the complete windows on the primary screen with shared pixel edges.
screenUnits = get(0, 'Units');
set(0, 'Units', 'pixels');
screenSize = get(0, 'ScreenSize');
set(0, 'Units', screenUnits);
xEdges = screenSize(1) + round(screenSize(3) * linspace(0.01, 0.99, 4));
yEdges = screenSize(2) + round(screenSize(4) * linspace(0.04, 0.94, 3));
for figNo = 1:6
    col = mod(figNo - 1, 3) + 1;
    row = 2 - floor((figNo - 1) / 3);
    fig = findall(0, 'Type', 'figure', 'Number', figNo);
    set(fig, 'WindowStyle', 'normal');
    if isprop(fig, 'WindowState')
        set(fig, 'WindowState', 'normal');
    end
    set(fig, 'Units', 'pixels', 'OuterPosition', ...
        [xEdges(col), yEdges(row), diff(xEdges(col:col+1)), diff(yEdges(row:row+1))]);
end

end

% ------------------------------------------------------------------------------
% FUNCTIONS
% ------------------------------------------------------------------------------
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
set(gcf, 'Name', figureName, 'NumberTitle', 'off');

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
