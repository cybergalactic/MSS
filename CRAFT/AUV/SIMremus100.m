function SIMremus100()
% This script simulates the Remus 100 Autonomous Underwater Vehicle (AUV) 
% under depth and heading control in ocean currents and directional waves.
% It supports Euler angle and unit quaternion kinematics and features
% advanced control strategies including PID pole-placement, integral sliding 
% mode control for heading, and Adaptive Line-of-Sight (ALOS) guidance for 2.5-D 
% and 3-D path following. For 2.5-D path following the desired pitch angle is 
% computed using a gradient-based outer-loop depth control law (gradient descent 
% on the depth tracking error).
%
% Wave excitation and diagonal mean drift are evaluated at the Capytaine
% reference CG every 0.1 s and transferred to the hull origin CO. The
% deep-water attenuation scales first-order loads by exp(-k*Delta_d) and
% mean drift by exp(-2*k*Delta_d), with Delta_d measured below the RAO depth.
% The analytical REMUS mass matrix maps the resulting loads to acceleration.
%
% Dependencies:
%   remus100.m            - Dynamics of the Remus 100 AUV
%   oceanCurrents.m       - Steady and bounded stochastic ocean currents
%   waveInitialization.m  - Directional spectrum and RAO setup
%   waveForceRAO.m        - First-order wave forces and elevation
%   waveDriftRAO.m        - Second-order mean wave-drift loads
%   integralSMCheading.m  - Integral sliding mode control for heading
%   refModel.m            - Reference model for autopilot systems
%   ALOSpsi.m             - 2-D ALOS guidance algorithm for path following
%   ALOS3D.m              - 3-D ALOS guidance algorithm for path following
%   LOSobserver.m         - Observer for LOS guidance 
%   q2euler.m, ssa.m      - Utilities for quaternion to Euler conversion 
%                           and angle wrapping
%   displayVehicleData    - Display the vehicle data and an image of the vehicle
%
% References:
%   E. M. Coates and T. I. Fossen (2026). A Spherical Amplitude–Phase Formulation 
%       for 3-D Adaptive Line-of-Sight (ALOS) Guidance with USGES Stability
%       Guarantees, Automatica 194, 113149S. 
%   T. I. Fossen & P. Aguiar (2024). A Uniform Semiglobal Exponential  
%      Stable Adaptive Line-of-Sight (ALOS) Guidance Law for 3-D Path 
%      Following. Automatica, 163, 111556. 
%      https://doi.org/10.1016/j.automatica.2024.111556
%
% Author: Thor I. Fossen
% Date: 2021-06-28
% Revisions:
%   2022-02-01: Autopilots redesign.
%   2022-05-06: Tuning update for remus100 dynamics.
%   2022-05-08: Support for quaternion kinematics.
%   2024-04-02: Simulation options for 3-D ALOS (Fossen and Aguiar 2024).
%   2024-04-21: Extended compatibility with GNU Octave.
%   2024-06-07: Included display of vehicle data using displayVehicleData.m.
%   2024-07-10: Improved numerical accuracy by replacing Euler's method
%               with RK4 for the Euler angle representation.
%   2025-04-25: Improved logic and minor updates.
%   2025-05-13: Crab angle plots based on spherical amplitude-phase 
%               representation (Coates and Fossen 2025).
%   2025-10-06: Redesigned the depth controller using outer-loop gradient descent.
%   2025-12-07: Added control method for gradient-based depth control and 2.5-D ALOS.
%   2026-11-02: The depth reference model of control method 3 has its own
%               acceleration state a_d_z. The propeller speed ramp
%               stops at n_d instead of alternating around it (E. Krizman).
%   2026-11-02: Use bounded Gauss-Markov currents from oceanCurrents.
%               Use BODY current components for AoA and sideslip diagnostics.
%   2026-11-03: Use the pitch-rate error q - q_d in PID derivative feedback.
%   2026-11-12: Add depth anti-windup at the pitch limit and use a third-order
%               depth reference model with vertical-velocity feedforward in
%               control methods 1 and 2 (E. Krizman).
%   2026-11-12: Control method 3 uses the same depth reference propagation,
%               vertical-velocity feedforward and anti-windup as methods 1 a
%               and 2 (E. Krizman).
%   2026-11-13: Reduce the heading observer gain K_f_psi in methods 3 and 4 to
%               soften rudder transients at waypoint switches.
%   2026-12-25: Add wave and current GUI settings and depth-attenuated
%               Capytaine excitation and mean drift at the hull origin.

clearvars;                               % Clear all variables from memory
clear integralSMCheading ALOS3D ALOSpsi; % Clear persistent states 
close all;                               % Close all open figure windows

% ==============================================================================
% SIMULATOR CONFIGURATION
% ==============================================================================
h = 0.05;                           % Sampling time (s)
T_final = 1400;	                    % Final simulation time (s)
RAO_update_period = 0.1;            % RAO update period (s)

[ControlFlag, KinematicsFlag, environment, current] = controlMethod();
if isempty(ControlFlag)
    return
end

% Use the Capytaine data for wave excitation and mean drift. The REMUS
% dynamics and autopilot inertia come from the analytical model
waveModel = [];
initialDepth = 0;
if environment.Hs > 0
    data = load(resolveHydroVesselFile('remus100.mat'), 'vessel');
    vessel = data.vessel;
    H_wave = Hmtrx(vessel.r_bG); % CO to the Capytaine reference CG
    initialDepth = vessel.main.submergenceDepth;
    environment.spectrumType = 'JONSWAP';
    environment.spreadingFlag = true;
    environment.numFreqIntervals = 100;
    environment.numDirections = 24;

    % Keep the seeded wave realization independent of the current RNG.
    savedRng = rng;
    restoreRng = onCleanup(@() rng(savedRng));
    rng(1, 'twister');
    [environment, waveModel] = waveInitialization(vessel, environment);
    clear restoreRng
end

% Define waypoints for 3D path following
wpt.pos.x = [0  -20 -100   0  200, 200  400];
wpt.pos.y = [0  200  600 950 1300 1800 2200];
wpt.pos.z = [initialDepth 10 100 100 50 50 50];

% Initialize position and orientation
xn = 0; yn = 0; zn = initialDepth;  % Initial North-East-Down positions (m)
phi = 0; theta = 0;                 % Initial Euler angles (radians)
psi = atan2(wpt.pos.y(2) - wpt.pos.y(1), ...
    wpt.pos.x(2) - wpt.pos.x(1));   % Yaw angle towards next waypoint
U = 1;                              % Initial speed (m/s)

% Initial control and state setup
theta_d = 0; q_d = 0;               % Initial pitch references
psi_d = psi; r_d = 0; a_d = 0;      % Initial yaw references

% State vector initialization
if KinematicsFlag == 1  % Euler angles
    x = [U; zeros(5,1); xn; yn; zn; phi; theta; psi];
else % Unit quaternions
    quat = euler2q(phi, theta, psi);
    x = [U; zeros(5,1); xn; yn; zn; quat];
end

% ------------------------------------------------------------------------------
% Ocean current (Fossen 2027, Section 10.3)
% ------------------------------------------------------------------------------
% For stochastic operation, set speed and angle limits about the GUI mean.
current.parameters.h = 1.0;    % Current sampling interval (s)
current.parameters.mean = [current.Vc; current.betaVc; current.gammaVc];
current.parameters.T = [100; 200; 200]; % Correlation times (s)
current.parameters.sigma = [0.014*current.Vc; deg2rad(0.5); deg2rad(0.1)];
current.parameters.min = [0.5*current.Vc; current.betaVc-deg2rad(20); ...
    max(-pi/2, current.gammaVc-deg2rad(15))];
current.parameters.max = [1.5*current.Vc; current.betaVc+deg2rad(20); ...
    min(pi/2, current.gammaVc+deg2rad(15))];
current.parameters.id = 'SIMremus100';

% Initialize propeller dynamics
n_max = 1525;                  % Maximum propeller speed (RPM)
n_rate = 0.1;                  % Rate limit (RPM per update)
n_p = 1000;                    % Initial propeller speed (RPM)
n_d = 1300;                    % Desired propeller speed (RPM)

% Time vector initialization
t = 0:h:T_final;               % Time vector from 0 to T_final
nTimeSteps = length(t);        % Number of time steps

% ==============================================================================
% CONTROL SYSTEM CONFIGURATION
% ==============================================================================
delta_max = deg2rad(20);       % Maximum rudder and stern angle (rad)

% Setup for depth and heading control
z_max = 100;                   % Maximum depth (m)
psi_step = deg2rad(-60);       % Step change in heading angle (rad)
z_step = 30;                   % Step change in depth, max 100 m

% Integral states for autopilots
z_int = 0;                     % Integral state for depth control
theta_int = 0;                 % Integral state for pitch control
psi_int = 0;                   % Integral state for yaw control

% Depth controller (successive-loop closure)
z_d = zn;                      % Initial desired depth (m)
zdot_d = 0;                    % Initial desired vertical velocity (m/s)
a_d_z = 0;                     % Initial desired vertical acceleration (m/s^2)
Kp_z = 0.1;                    % Proportional gain for depth
T_z = 100;                     % Time constant for integral action in depth control
k_grad = 0.1;                  % Gain for computation of theta_d

[~,~,Mauv] = remus100();       % Remus 100 mass matrix
w_theta = 0.8;                 % Natural frequency in pitch (rad/s)
Kp_theta = Mauv(5,5) * w_theta^2; % Proportional gain for pitch control
Kd_theta = Mauv(5,5) * 2 * 0.8 * w_theta; % Derivative gain for pitch control
Ki_theta = Kp_theta * w_theta / 10; % Integral gain for pitch control

wn_d_z = 0.05;                  % Natural frequency of the depth reference model
w_max = 3.0;                    % Maximum desired vertical speed (m/s)
theta_max = deg2rad(30.0);      % Maximum pitch angle (rad)

% Heading control parameters (using Nomoto model)
K_yaw = 5 / 20;                % Gain, max rate of turn over max. rudder angle
T_yaw = 1;                     % Time constant for yaw dynamics
zeta_d_psi = 1.0;              % Desired damping ratio for yaw control
wn_d_psi = 0.1;                % Natural frequency for yaw control
r_max = deg2rad(5.0);          % Maximum allowable rate of turn (rad/s)

% Heading autopilot (Equation 16.479 in Fossen 2027)
% sigma = r-r_d + 2*lambda*ssa(psi-psi_d) + lambda^2 * integral(ssa(psi-psi_d))
% delta = (T_yaw*r_r_dot + r_r - K_d*sigma - K_sigma*(sigma/phi_b)) / K_yaw
lambda = 0.1;
phi_b = 0.1;                   % Boundary layer thickness

if ControlFlag == 1 % PID control parameters
    K_d = 0.5;                 % Derivative gain for PID controller
    K_sigma = 0;               % Gain for SMC (inactive when using PID)
else                % SMC control parameters
    K_d = 0;                   % Derivative gain inactive in SMC mode
    K_sigma = 0.05;            % Sliding mode control gain
end

% ==============================================================================
% ALOS PATH-FOLLOWING PARAMETERS
% ==============================================================================
Delta_h = 20;               % Horizontal look-ahead distance (m)
Delta_v = 20;               % Vertical look-ahead distance (m)
gamma_h = 0.001;            % Adaptive gain, horizontal plane
gamma_v = 0.001;            % Adaptive gain, vertical plane
M_theta = deg2rad(20);      % Maximum value of estimates, alpha_c, beta_c

% Additional parameters for straight-line path following
R_switch = 5;               % Radius of switching circle
K_f_psi = 0.2;              % Heading observer gain for 2.5-D and 3-D ALOS
K_f_theta = 0.5;            % Pitch observer gain for 3-D ALOS

% ==============================================================================
% INPUT RANGE CHECK
% ==============================================================================
rangeCheck(n_d, 0, n_max); 
rangeCheck(z_step, 0, z_max);
rangeCheck(U, 0, 5);

% ==============================================================================
% MAIN LOOP
% ==============================================================================
simData = zeros(nTimeSteps, length(x) + 10); % Preallocate table for simulation data
alosData = zeros(nTimeSteps, 4); % Preallocate table for ALOS guidance data
currentData = zeros(nTimeSteps, 3); % BODY current velocity for diagnostics
tau_wave = zeros(6,1);
if ~isempty(waveModel)
    waveData = zeros(nTimeSteps, 13); % First-order load, drift at CO and elevation
    nextRAOtime = 0;
end

disp('Simulating...');
for i = 1:nTimeSteps

    % Measurements
    u = x(1);                  % Surge velocity (m/s)
    v = x(2);                  % Sway veloiciy (m/s)
    w = x(3);                  % Heave velocity (m/s)
    q = x(5);                  % Pitch rate (rad/s)
    r = x(6);                  % Yaw rate (rad/s)
    xn = x(7);                 % North position (m)
    yn = x(8);                 % East position (m)
    zn = x(9);                 % Down position (m), depth

    % Kinematic representation
    switch KinematicsFlag
        case 1
            phi = x(10); theta = x(11); psi = x(12); % Euler angles
            R = Rzyx(phi, theta, psi);
        otherwise
            [phi,theta,psi] = q2euler(x(10:13)); % Quaternion to Euler angles
            R = Rquat(x(10:13));
    end

    % Sample the current at t(i), then pass the existing NED inputs to the model.
    [nu_c, ~] = oceanCurrents(current.Vc, current.betaVc, current.gammaVc, ...
        x(10:end), x(4:6), current.model, current.parameters, t(i));
    v_c_n = R * nu_c(1:3);
    Vc = hypot(v_c_n(1), v_c_n(2));
    betaVc = atan2(v_c_n(2), v_c_n(1));
    vD_c = v_c_n(3);
    currentData(i,:) = nu_c(1:3)';

    % Control systems 
    switch ControlFlag

        case {1, 2}  % Gradient-based depth control and heading autopilot
            % Depth command, z_ref, and heading angle command, psi_ref
            if t(i) > 200
                z_ref = z_step;
                psi_ref = psi_step;
            else
                z_ref = 10;
                psi_ref = deg2rad(0);
            end

           % Depth autopilot using the stern planes 
            delta_s = -Kp_theta * ssa(theta - theta_d)...   % PID
               - Kd_theta * (q - q_d) - Ki_theta * theta_int;
            delta_s = sat(delta_s, delta_max);

            % Vertical-plane kinematics and outer-loop depth control:
            %   z_dot = -u * sin(theta) + w * cos(theta)
            %   e_z = zn - z_d,  sigma = z_dot - alpha_z
            %   alpha_z = zdot_d - Kp_z * (e_z + z_int/T_z)
            % When sigma = 0, e_z_dot = -Kp_z * (e_z + z_int/T_z).
            sigma = -u * sin(theta) + w * cos(theta) - zdot_d ...
                + Kp_z * ((zn - z_d) + z_int/T_z);

            % Gradient-descent update using J = 1/2 * sigma^2 to drive sigma to 0:            
            % Residual sensitivity: d(sigma)/d(theta)
            % Gradient: dJ/d(theta) = d(sigma)/d(theta) * sigma
            if abs(w/u) > 0.176 % abs(w/u) > 10 deg
                gradJ = -(u * cos(theta) + w * sin(theta));
            else % Simplified gradient when abs(w/u) < 10 deg
                gradJ = -sign(u);
            end

            % Propagate gradient-based depth command (k+1)
            theta_d = theta_d - h * k_grad * gradJ * sigma;
            theta_d = sat(theta_d, theta_max);

            % Heading autopilot using the tail rudder
            delta_r = integralSMCheading(psi, r, psi_d, r_d, a_d, ...
                K_d, K_sigma, lambda, phi_b, K_yaw, T_yaw, h);
            delta_r = sat(delta_r, delta_max);

            % Propagate reference model for heading angle (k+1)
            [psi_d, r_d, a_d] = refModel(psi_d, r_d, a_d, psi_ref, r_max,...
                zeta_d_psi, wn_d_psi, h, 1);

        case 3 % 2-D ALOS guidance law
           % Depth autopilot using the stern planes 
            delta_s = -Kp_theta * ssa(theta - theta_d)...   % PID
               - Kd_theta * (q - q_d) - Ki_theta * theta_int;
            delta_s = sat(delta_s, delta_max);

            % Heading autopilot using the tail rudder (integral SMC)
            delta_r = integralSMCheading(psi, r, psi_d, r_d, a_d, ...
                K_d, K_sigma, 1, phi_b, K_yaw, T_yaw, h);
            delta_r = sat(delta_r, delta_max);

            % 2-D ALOS guidance law 
            [psi_ref,~,~,k_active] = ALOSpsi(xn,yn,Delta_h,gamma_h,h,R_switch,wpt);
            z_ref = wpt.pos.z(k_active); % Use z-coordinate as depth reference

            % Gradient-based depth command (down position)
            sigma = -u * sin(theta) + w * cos(theta) - zdot_d ...
                + Kp_z * ((zn - z_d) + (1/T_z) * z_int);

            gradJ = -(u * cos(theta) + w * sin(theta));

            % Propagate gradient-based depth command (k+1)
            theta_d = theta_d - h * k_grad * gradJ * sigma;
            theta_d = sat(theta_d, theta_max);
            
            % Propagate ALOS observer (k+1)
            [psi_d, r_d] = LOSobserver(psi_d, r_d, psi_ref, h, K_f_psi);
            r_d = sat(r_d, r_max);

        otherwise % Control flag 4 (3-D ALOS path-following)
            % Heading autopilot using the tail rudder (integral SMC)
            delta_r = integralSMCheading(psi, r, psi_d, r_d, a_d, ...
                K_d, K_sigma, 1, phi_b, K_yaw, T_yaw, h);
            delta_r = sat(delta_r, delta_max);

            % Depth autopilot using the stern planes (PID)
            delta_s = -Kp_theta * ssa(theta - theta_d)...
                - Kd_theta * (q - q_d) - Ki_theta * theta_int;
            delta_s = sat(delta_s, delta_max);

            % 3-D ALOS guidance law
            [psi_ref, theta_ref, y_e, z_e, alpha_c_hat, beta_c_hat] = ...
                ALOS3D(xn, yn, zn, Delta_h, Delta_v, gamma_h, gamma_v,...
                M_theta, h, R_switch, wpt);

            % Propagate ALOS observers
            [theta_d, q_d] = LOSobserver(theta_d, q_d, theta_ref, h, K_f_theta);
            [psi_d, r_d] = LOSobserver(psi_d, r_d, psi_ref, h, K_f_psi);
            r_d = sat(r_d, r_max);

            % Store ALOS data in table
            alosData(i,:) = [y_e z_e alpha_c_hat beta_c_hat];
    end

   % Propeller speed (RPM)
   n_p = n_p + sat(n_d - n_p, n_rate);   % ramp to n_d, no overshoot
   n_p = sat(n_p, n_max);

   % Control input vector
   ui = [delta_r -delta_s n_p]';            

   % Store simulation data in a table
   simData(i,:) = [z_d theta_d psi_d r_d Vc betaVc vD_c ui' x'];

   if ~isempty(waveModel)
       updateTime = t(i) + 10*eps(max(1,t(i)));
       if updateTime >= nextRAOtime
           [tau_wave1_CG, waveElevation, waveModel] = waveForceRAO( ...
               t(i), waveModel, hypot(u,v), psi, environment.beta_wave, zn);
           tau_wave2_CG = waveDriftRAO(waveModel, psi, environment.beta_wave, zn);
           tau_wave1 = H_wave' * tau_wave1_CG;
           tau_wave2 = H_wave' * tau_wave2_CG;
           tau_wave = tau_wave1 + tau_wave2;
           nextRAOtime = (floor(updateTime / RAO_update_period) + 1) * RAO_update_period;
       end
       waveData(i,:) = [tau_wave1' tau_wave2' waveElevation];
   end

   % Hold the sampled NED current and wave loads fixed during the step.
   if KinematicsFlag == 1
       % Euler angles x = [ u v w p q r x y z phi theta psi ]'
       x = rk4(@remus100WithWaves, h, x, ui, Vc, betaVc, vD_c, tau_wave);
   else
       % Unit quaternions x = [ u v w p q r x y z eta eps1 eps2 eps3 ]'
       xdot = remus100WithWaves(x, ui, Vc, betaVc, vD_c, tau_wave);
       quat = x(10:13);                            % Unit quaternion
       x(1:6) = x(1:6) + h * xdot(1:6);            % Forward Euler
       x(7:9) = x(7:9) + h * Rquat(quat) * x(1:3); % Backward Euler
       quat = expm(Tquat(x(4:6)) * h) * quat;  % Exact quat. discretization
       x(10:13) = quat / norm(quat);           % Normalization
   end

   % Euler's integration method (k+1)
   % Depth anti-windup in methods 1, 2 and 3 allows the integral to unwind
   % while the pitch command is saturated.
   e_z = zn - z_d;
   if ControlFlag == 4 || ...
           abs(theta_d) < theta_max || sign(e_z) ~= sign(theta_d)
       z_int = z_int + h * e_z;
   end
   theta_int = theta_int + h * ssa( theta - theta_d );
   psi_int = psi_int + h * ssa( psi - psi_d );

   % Propagate the depth reference after using the current sample.
   if ControlFlag <= 3
       [z_d, zdot_d, a_d_z] = refModel(z_d, zdot_d, a_d_z, ...
           z_ref, w_max, 1.0, wn_d_z, h, 0);
   end

end

% ==============================================================================
% PLOTS
% ==============================================================================
scrSz = get(0, 'ScreenSize'); % Returns [left bottom width height]
legendLocation = 'northeast'; legendSize = 11;

% simData = [z_d theta_d psi_d r_d Vc betaVc vD_c ui' x']
z_d     = simData(:,1);
theta_d = simData(:,2);
psi_d   = simData(:,3);
r_d     = simData(:,4);
Vc      = simData(:,5);
betaVc  = simData(:,6);
vD_c      = simData(:,7);
ui       = simData(:,8:10);
nu      = simData(:,11:16);
u = nu(:,1); v = nu(:,2); w = nu(:,3);
p = nu(:,4); q = nu(:,5); r = nu(:,6);

if (KinematicsFlag == 1) % Euler angle representation
    eta = simData(:,17:22);
else % Transform the unit quaternions to Euler angles
    quaternion = simData(:,20:23);
    phi = zeros(nTimeSteps,1); theta = zeros(nTimeSteps,1); psi = zeros(nTimeSteps,1);
    for i = 1:length(t)
        [phi(i,1),theta(i,1),psi(i,1)] = q2euler(quaternion(i,:));
    end
    eta = [simData(:,17:19) phi theta psi];
end
phi = eta(:,4); theta = eta(:,5); psi = eta(:,6);

% alosData = [y_e z_e alpha_c_hat beta_c_hat]
y_e = alosData(:,1);
z_e = alosData(:,2);
alpha_c_hat = alosData(:,3);
beta_c_hat = alosData(:,4);

% Ocean current velocities expressed in the same BODY frame as nu.
uc = currentData(:,1);
vc = currentData(:,2);
wc_body = currentData(:,3);

% Crab angles, AoA and SSA
U = sqrt(u.^2+v.^2+w.^2); % Speed
gamma = asin( (u.*sin(theta)-(v.*sin(phi)+w.*cos(phi)).*cos(theta)) ./ U );
alpha_c = theta - gamma; % Vertical crab angle
beta_c = atan2(v.*cos(phi)-w.*sin(phi), ...
    u.*cos(theta)+(v.*sin(phi)+w.*cos(phi)).*sin(theta)); % Horizontal crab angle
alpha = atan2(w-wc_body, u-uc); % AoA
beta = atan2(v-vc, hypot(u-uc, w-wc_body)); % Classical SSA

% ------------------------------------------------------------------------------
% Generalized velocity
% ------------------------------------------------------------------------------
figure(1);
set(gcf,'Position',[1, 1, scrSz(3)/3, scrSz(4)]);
subplot(611),plot(t,u)
xlabel('Time (s)'),title('Surge velocity (m/s)'),grid
subplot(612),plot(t,v)
xlabel('Time (s)'),title('Sway velocity (m/s)'),grid
subplot(613),plot(t,w)
xlabel('Time (s)'),title('Heave velocity (m/s)'),grid
subplot(614),plot(t,(180/pi)*p)
xlabel('Time (s)'),title('Roll rate (deg/s)'),grid
subplot(615),plot(t,(180/pi)*q)
xlabel('Time (s)'),title('Pitch rate (deg/s)'),grid
subplot(616),plot(t,(180/pi)*r)
xlabel('Time (s)'),title('Yaw rate (deg/s)'),grid
set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',legendSize)

% ------------------------------------------------------------------------------
% Heave position and Euler angles
% ------------------------------------------------------------------------------
figure(2);
set(gcf,'Position',[scrSz(3)/3, 1, scrSz(3)/3, scrSz(4)]);
subplot(411)
if ControlFlag == 4 % 3-D ALOS commands pitch directly
    plot(t,eta(:,3))
else
    plot(t,eta(:,3),t,z_d,'-.')
    legend('True','Desired', 'Location', legendLocation)
end
xlabel('Time (s)'),title('Heave position (m)'),grid
subplot(412),plot(t,rad2deg(eta(:,4)))
xlabel('Time (s)'),title('Roll angle (deg)'),grid
subplot(413),plot(t,rad2deg(eta(:,5)),t,rad2deg(theta_d),'-.')
xlabel('Time (s)'),title('Pitch angle (deg)'),grid
legend('True','Desired', 'Location', legendLocation)
subplot(414),plot(t,rad2deg(eta(:,6)),t,rad2deg(psi_d),'-.')
xlabel('Time (s)'),title('Yaw angle (deg)'),grid
legend('True','Desired', 'Location', legendLocation)
set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',legendSize)

% ------------------------------------------------------------------------------
% Control signals
% ------------------------------------------------------------------------------
figure(3);
set(gcf,'Position',[2*scrSz(3)/3,scrSz(4)/2,scrSz(3)/3,scrSz(4)/2]);
subplot(311),plot(t,rad2deg(ui(:,1)))
xlabel('Time (s)'),title('Rudder command \delta_r (deg)'),grid
subplot(312),plot(t,rad2deg(ui(:,2)))
xlabel('Time (s)'),title('Stern-plane command \delta_s (deg)'),grid
subplot(313),plot(t,ui(:,3))
xlabel('Time (s)'),title('Propeller speed command n (rpm)'),grid
set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)

% ------------------------------------------------------------------------------
% Ocean currents and speed
% ------------------------------------------------------------------------------
figure(4);
set(gcf,'Position',[2*scrSz(3)/3,1,scrSz(3)/3,scrSz(4)/2]);
subplot(311),plot(t,hypot(nu(:,1),nu(:,2)),t,hypot(uc,vc))
xlabel('Time (s)'),grid
legend('Vehicle BODY horizontal speed (m/s)','Current BODY horizontal speed (m/s)',...
    'Location',legendLocation)
subplot(312),plot(t,nu(:,3),t,wc_body)
xlabel('Time (s)'),grid
legend('Vehicle heave velocity (m/s)','Current BODY heave velocity (m/s)',...
    'Location',legendLocation)
subplot(313),plot(t,rad2deg(betaVc),'r')
xlabel('Time (s)'),grid
legend('Ocean current direction (deg)','Location',legendLocation)
set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',legendSize)

% ------------------------------------------------------------------------------
% Crab angles, SSA and AoA
% ------------------------------------------------------------------------------
if ControlFlag == 4 % 3-D ALOS
    figure(5);
    set(gcf,'Position',[100,scrSz(4)/2,scrSz(3)/3,scrSz(4)]);
    subplot(311)
    plot(t,rad2deg(alpha),'g',t,rad2deg(alpha_c),'b',...
        t,rad2deg(alpha_c_hat),'r')
    title('Vertical crab angle and AoA (deg)')
    xlabel('Time (s)')
    grid
    legend('\alpha Angle of attack (AoA)','\alpha_c Vertical crab angle',...
        '\alpha_c ALOS estimate','Location',legendLocation)
    subplot(312)
    plot(t,rad2deg(beta),'g',t,rad2deg(beta_c),'b',...
        t,rad2deg(beta_c_hat),'r')
    title('Horizontal crab angle and SSA (deg)')
    xlabel('Time (s)')
    grid
    legend('\beta Sideslip angle (SSA)','\beta_c Horizontal crab angle',...
        '\beta_c ALOS estimate','Location',legendLocation)
    subplot(313)
    plot(t,y_e,t,z_e)
    title('Tracking errors (m)'),grid
    xlabel('Time (s)')
    legend('Cross-track error y_e^p','Vertical-track error z_e^p', 'Location', legendLocation)
    set(findall(gcf,'type','line'),'linewidth',1.5)
    set(findall(gcf,'type','text'),'FontSize',12)
    set(findall(gcf,'type','legend'),'FontSize',legendSize)
end

% ------------------------------------------------------------------------------
% 2-D position plots with waypoints
% ------------------------------------------------------------------------------
if ControlFlag == 3 || ControlFlag == 4 % 2.5-D and 3-D ALOS
    figure(6);
    set(gcf,'Position',[300,200,scrSz(3)/3,scrSz(4)/2]);
    subplot(211);
    plot(eta(:,2), eta(:,1));
    hold on;
    plot(wpt.pos.y, wpt.pos.x, 'rx', 'MarkerSize', 10);
    hold off;
    xlabel('East');
    ylabel('North');
    title('North-East plot (m)');
    xlim([0, 2500]);
    axis('equal');
    grid on;
    subplot(212);
    plot(eta(:,2), eta(:,3));
    hold on;
    plot(wpt.pos.y, wpt.pos.z, 'rx', 'MarkerSize', 10);
    hold off;
    xlim([0, 2500]);
    ylim([0, 150]);
    xlabel('East');
    ylabel('Down');
    title('Down-East plot (m)');
    grid on;
    legend('Actual path', 'Waypoints', 'Location', legendLocation);
    set(findall(gcf, 'type', 'line'), 'LineWidth', 1.5);
    set(findall(gcf, 'type', 'text'), 'FontSize', 12);
    set(findall(gcf, 'type', 'legend'), 'FontSize', legendSize);
end

% ------------------------------------------------------------------------------
% 3-D position plot with waypoints
% ------------------------------------------------------------------------------
if ControlFlag == 4 % 3-D ALOS
    figure(7);
    plot3(eta(:,2),eta(:,1),eta(:,3))
    hold on;
    plot3(wpt.pos.y, wpt.pos.x, wpt.pos.z, 'ro', 'MarkerSize', 15);
    hold off
    title('North-East-Down plot (m)')
    xlabel('East'); ylabel('North'); zlabel('Down');
    legend('Actual path','Waypoints','Location',legendLocation),grid
    set(gca, 'ZDir', 'reverse');
    set(findall(gcf,'type','line'),'linewidth',1.5)
    set(findall(gcf,'type','text'),'FontSize',12)
    set(findall(gcf,'type','legend'),'FontSize',legendSize)
    view(-25, 30);  % view(AZ,EL)
end

% Wave loads at CO and incident surface elevation.
if ~isempty(waveModel)
    waveNames = {'First-order wave excitation at CO', ...
        'Second-order mean drift at CO'};
    loadNames = {'Surge (N)', 'Sway (N)', 'Heave (N)', ...
                 'Roll (N m)', 'Pitch (N m)', 'Yaw (N m)'};
    for order = 1:2
        figure(8+order);
        set(gcf, 'Name', waveNames{order}, 'NumberTitle', 'off');
        for dof = 1:6
            subplot(3, 2, dof);
            plot(t, waveData(:, 6*(order-1)+dof), 'LineWidth', 1.5);
            ylabel(loadNames{dof});
            xlabel('Time (s)');
            grid on;
        end
    end
    figure(11);
    plot(t, waveData(:,13), 'LineWidth', 1.5);
    title(sprintf('Incident wave elevation, H_s = %.2f m, T_p = %.2f s', ...
        environment.Hs, 2*pi/environment.w0));
    xlabel('Time (s)');
    ylabel('Elevation (m)');
    grid on;
end

% Display the vehicle data and an image of the vehicle
vehicleData = {...
    'Length', '1.6 m',...
    'Diameter', '19 cm',...
    'Mass', '31.9 kg',...
    'Max speed', '2.5 m/s',...
    'Max propeller speed', '1525 RPM',...
    'Hydrodynamic model', 'First principles',...
    'Photo credit', 'Maritime Robotics AS'};
displayVehicleData('Remus100 AUV', vehicleData, 'remus100.jpg', 8);

end % SIMremus100

% ==============================================================================
% FUNCTIONS
% ==============================================================================
function [ControlFlag, KinematicsFlag, environment, current] = controlMethod()
[ControlFlag, KinematicsFlag, environment, current] = deal([]);
[Vc, betaVcDeg, vD_c, currentModelIndex] = deal([]);
f = figure('Position', [300 90 900 615], 'Name', 'REMUS 100 Simulation Parameters', ...
    'MenuBar', 'none', 'NumberTitle', 'off', 'Resize', 'off', ...
    'WindowStyle', 'modal', 'CloseRequestFcn', @onCancel);

controlGroup = uibuttongroup('Parent', f, 'Units', 'pixels', ...
    'Position', [15 433 870 167], 'Title', 'Control Methods', ...
    'FontSize', 14, 'FontWeight', 'bold');
methods = {'Gradient-based depth and pole-placement PID heading control', ...
    'Gradient-based depth and integral sliding-mode heading control', ...
    '2.5-D ALOS with gradient-based depth and integral SMC heading control', ...
    '3-D ALOS with pitch PID and integral SMC heading control'};
controlRadio = cell(size(methods));
for k = 1:numel(methods)
    controlRadio{k} = uicontrol(controlGroup, 'Style', 'radiobutton', ...
        'String', methods{k}, 'FontSize', 13, 'Tag', num2str(k), ...
        'Position', [15 112-(k-1)*33 830 29]);
end
set(controlGroup, 'SelectedObject', controlRadio{4}); % Default to 3-D ALOS

kinematicsGroup = uibuttongroup('Parent', f, 'Units', 'pixels', ...
    'Position', [15 354 870 66], 'Title', 'Kinematics Representation', ...
    'FontSize', 14, 'FontWeight', 'bold');
uicontrol(kinematicsGroup, 'Style', 'radiobutton', 'String', 'Euler angles', ...
    'FontSize', 13, 'Tag', '1', 'Position', [15 10 245 28]);
quatRadio = uicontrol(kinematicsGroup, 'Style', 'radiobutton', ...
    'String', 'Unit quaternions', 'FontSize', 13, 'Tag', '2', ...
    'Position', [295 10 250 28]);
set(kinematicsGroup, 'SelectedObject', quatRadio);

% Default sea state agrees with the FossenMarineCraftModel REMUS example.
wavePanel = uipanel('Parent', f, 'Units', 'pixels', ...
    'Position', [15 227 870 114], 'Title', 'Directional JONSWAP Wave Spectrum', ...
    'FontSize', 14, 'FontWeight', 'bold');
editHs = remusNumberField(wavePanel, ...
    'Significant wave height Hs (m, 0 for calm)', 20, 57, '1.0');
editW0 = remusNumberField(wavePanel, 'Peak frequency (rad/s)', 300, 57, '1.5');
editBetaWave = remusNumberField(wavePanel, ...
    'Wave direction, towards (deg NED)', 580, 57, '140');

currentPanel = uipanel('Parent', f, 'Units', 'pixels', ...
    'Position', [15 74 870 140], 'Title', 'Ocean Currents', ...
    'FontSize', 14, 'FontWeight', 'bold');
editVc = remusNumberField(currentPanel, 'Horizontal speed (m/s)', 20, 88, '0.5');
editBetaVc = remusNumberField(currentPanel, ...
    'Current direction, towards (deg NED)', 300, 88, '30');
editVD = remusNumberField(currentPanel, ...
    'Vertical speed (m/s, positive down)', 580, 88, '0.1');
uicontrol(currentPanel, 'Style', 'text', 'String', 'Current model', ...
    'HorizontalAlignment', 'left', 'FontSize', 12, 'Position', [20 14 100 24]);
currentModels = {'stochastic', 'constant'};
currentLabels = {'Stochastic', 'Steady'};
currentModel = uicontrol(currentPanel, 'Style', 'popupmenu', ...
    'String', currentLabels, ...
    'FontSize', 13, 'Value', 1, 'Position', [127 13 160 27]);

uicontrol(f, 'Style', 'pushbutton', 'String', 'Start simulation', ...
    'FontSize', 13, 'Position', [15 16 170 40], 'Callback', @onStart);
uicontrol(f, 'Style', 'pushbutton', 'String', 'Cancel', ...
    'FontSize', 13, 'Position', [200 16 110 40], 'Callback', @onCancel);
uiwait(f);
if ishandle(f)
    delete(f);
end
if isempty(ControlFlag)
    return
end

disp('-----------------------------------------------------------------------');
disp('MSS toolbox: Remus 100 AUV');

if KinematicsFlag == 1
    disp('Kinematics:          Euler angle representation (12 states)');
else
    disp('Kinematics:          Unit quaternion representation (13 states)');
end

switch ControlFlag
    case 1
        % Method 1
        disp('Heading autopilot:   PID pole-placement control');
        disp('Depth autopilot:     Gradient-based depth control');

    case 2
        % Method 2
        disp('Heading autopilot:   Integral sliding-mode control (SMC)');
        disp('Depth autopilot:     Gradient-based depth control');

    case 3
        % Method 3: 2-D ALOS in the horizontal plane
        disp('Heading autopilot:   Integral sliding-mode control (SMC)');
        disp('Depth autopilot:     Gradient-based depth control');
        disp('Path-following:      ALOS guidance law for 2.5-D path following');

    case 4
        % Method 4: 3-D ALOS with spherical representation
        disp('Heading autopilot:   Integral sliding-mode control (SMC)');
        disp('Pitch autopilot:     PID pole-placement control');
        disp('Path-following:      ALOS guidance law for 3-D path following');

    otherwise
        disp('Unknown ControlFlag setting');
end


if environment.Hs > 0
    fprintf(['Sea state: Hs = %.2f m, peak frequency = %.2f rad/s, ' ...
        'direction = %.1f deg (towards)\n'], ...
        environment.Hs, environment.w0, rad2deg(environment.beta_wave));
else
    disp('Sea state: calm water');
end
fprintf(['Ocean current: %s, horizontal speed %.2f m/s, ' ...
    'direction %.1f deg, vertical speed %.2f m/s (positive down)\n'], ...
    currentLabels{currentModelIndex}, Vc, betaVcDeg, vD_c);
disp('------------------------------------------------------------------------');

    function onStart(~, ~)
        Hs = str2double(get(editHs, 'String'));
        w0 = str2double(get(editW0, 'String'));
        betaWaveDeg = str2double(get(editBetaWave, 'String'));
        Vc = str2double(get(editVc, 'String'));
        betaVcDeg = str2double(get(editBetaVc, 'String'));
        vD_c = str2double(get(editVD, 'String'));
        try
            validateattributes(Hs, {'numeric'}, ...
                {'scalar','real','finite','nonnegative'}, '', 'Hs');
            validateattributes(w0, {'numeric'}, ...
                {'scalar','real','finite','positive'}, '', 'Peak frequency');
            validateattributes(betaWaveDeg, {'numeric'}, ...
                {'scalar','real','finite'}, '', 'Wave direction');
            validateattributes(Vc, {'numeric'}, ...
                {'scalar','real','finite','nonnegative'}, '', 'Horizontal current speed');
            validateattributes(betaVcDeg, {'numeric'}, ...
                {'scalar','real','finite'}, '', 'Current direction');
            validateattributes(vD_c, {'numeric'}, ...
                {'scalar','real','finite'}, '', 'Vertical current speed');
        catch problem
            errordlg(problem.message, 'Check simulation settings');
            return
        end
        ControlFlag = str2double(get(get(controlGroup, 'SelectedObject'), 'Tag'));
        KinematicsFlag = str2double(get(get(kinematicsGroup, 'SelectedObject'), 'Tag'));
        environment = struct('Hs', Hs, 'w0', w0, 'beta_wave', deg2rad(betaWaveDeg));
        currentModelIndex = get(currentModel, 'Value');
        current = struct('Vc', hypot(Vc,vD_c), 'betaVc', deg2rad(betaVcDeg), ...
            'gammaVc', atan2(vD_c,Vc), 'model', currentModels{currentModelIndex});
        uiresume(f);
    end

    function onCancel(~, ~)
        ControlFlag = [];
        uiresume(f);
    end
end

function field = remusNumberField(parent, label, x, y, value)
uicontrol(parent, 'Style', 'text', 'String', label, ...
    'HorizontalAlignment', 'left', 'FontSize', 12, 'Position', [x y 267 23]);
field = uicontrol(parent, 'Style', 'edit', 'String', value, ...
    'FontSize', 13, 'Position', [x y-32 200 27]);
end

function xdot = remus100WithWaves(x, ui, Vc, betaVc, vD_c, tau_wave)
% Apply the external load at CO through the analytical REMUS mass matrix.
[xdot, ~, M] = remus100(x, ui, Vc, betaVc, vD_c);
xdot(1:6) = xdot(1:6) + M \ tau_wave;
end
