function SIMosv()
% SIMosv simulates dynamic positioning of the 82.8 m supply vessel in a constant
% ocean current, with wave-frequency (WF) motion from supply.mat. 
% osv.m evaluates the low-frequency (LF), power-based hull dynamics from 
% supply.mat. The state, DP setpoint, inertia used for PID tuning, and thruster 
% lever arms refer to the selected CO, which defaults to midships on the
% design waterline.
%
% The DP controller receives the LF state directly. Motion RAOs supply eta_WF 
% and nu_WF for the plotted total motion (Fossen 2027, Chapter 10). Set 
% environment.Hs = 0 for the current-only case.
%
% PIDnonlinearMIMO implements Fossen (2027, Algorithm 15.2). Allocation uses
% either a fixed-azimuth pseudoinverse with RPM saturation (ALLOC = 0) or
% constrained optimization with fmincon (ALLOC = 1, MATLAB Optimization
% Toolbox) as described in Fossen (2027, Section 15.1.4). GNU Octave selects
% ALLOC = 0 automatically.
%
% References:
%   Fossen, T. I. (2027). Handbook of Marine Craft Hydrodynamics and Motion
%     Control, 3rd ed., John Wiley & Sons Ltd., Chapter 15, Motion Control Systems.
%
%   Fossen, T. I. (2025). Maneuvering coefficient estimation from frequency-
%     dependent added mass and damping: A power-based approach. Ocean Engineering,
%     341, 122494. https://doi.org/10.1016/j.oceaneng.2025.122494
%
% Author:    Thor I. Fossen
% Date:      2024-03-25
% Revisions:
%   2024-07-10: Replaced Euler integration with RK4.
%   2026-12-04: Use supply.mat from MSS-Capytaine.  Set the fixed stern azimuths 
%               for sway authority in the default current and enforce rated RPM 
%               in fixed allocation. Add WF position and velocity using motion RAOs.

clear osv;              % Clear persistent vessel structure 'vessel'
clear PIDnonlinearMIMO; % Clear persistent variables from previous sessions
clearvars;              % Clear all other variables
close all;              % Close all windows

% ------------------------------------------------------------------------------
%% USER INPUTS
% ------------------------------------------------------------------------------
% Define control allocation mode
ALLOC = 1;                   % 0 - Use constant azimuth angles
                             % 1 - Dynamic optimization (MATLAB only)

% Fixed stern azimuth angles for stationkeeping in the default current.
alpha_fixed = deg2rad([-60; 60]);

% Define simulation parameters
T_final = 180;               % Final simulation time (s)
h = 0.05;                    % Sampling time (s)

% Define DP setpoints at CO
x_ref = 0;                   % Reference North position in meters
y_ref = 0;                   % Reference East position in meters
psi_ref = deg2rad(0);        % Reference yaw angle in radians
eta_ref = [x_ref, y_ref, psi_ref]';  % Reference positions and heading

% Environmental parameters
Vc = 0.5;                    % Ocean current speed in meters/second
betaVc = deg2rad(-140);      % Ocean current direction in radians

% JONSWAP wave spectrum
environment.spectrumType = 'JONSWAP';
environment.w0 = 1.0;                         % JONSWAP peak (rad/s)
environment.Hs = 2.5;                         % Significant wave height (m)
environment.spreadingFlag = false;
environment.numFreqIntervals = 100;
environment.numDirections = 1;
beta_wave = deg2rad(130);                     % NED wave propagation direction

% Match the power-based weighting of Fossen (2025, Eq. 7) to the JONSWAP peak.
% The power-based peak factor (4*0.74/5)^(1/4) is rounded to 0.8772.
omega_powerBased = environment.w0 / 0.8772;

% Use the same inertia and thruster data as the plant model.
osv([], [], [], [], omega_powerBased);  % Display vessel data
[~,~,M,thrusters,vessel] = osv([], [], [], [], omega_powerBased);
waterline_shift_m = -vessel.main.CG(:);

%% CO USER INPUTS
craft_CO_shift_m = waterline_shift_m;   % CG to CO in FSD metres, defaulting to midships at the waterline.
craft_CO_description = 'Midships on the design waterline';
fprintf('Simulation CO: %s\n', craft_CO_description);

% The existing plant accepts the state at midships on the design waterline.
r_CO_WL = waterline_shift_m - craft_CO_shift_m(:);
H_CO_WL = Hmtrx(r_CO_WL);
H_WL_CO = Hmtrx(-r_CO_WL);
M = H_CO_WL' * M * H_CO_WL;
K_max = diag(thrusters.K_max);
n_max = thrusters.n_max;
l_x = thrusters.l_x + r_CO_WL(1);
l_y = thrusters.l_y + r_CO_WL(2);

% Thruster configuration matrix
T_thr = thrConfig({'T', 'T', alpha_fixed(1), alpha_fixed(2)}, l_x, l_y);

% Dynamic optimization setup (if applicable)
az_max = deg2rad(60);  % Max azimuth rotation angle (rad)

% Bounds for control variables:
lb = [-az_max; -az_max; -ones(4,1); -inf(3,1)];
ub = -lb;

alpha_old = deg2rad([-28; 28]); % Initial angles for dynamic optimization
u_old = [0, 0, 0, 0]'; % Initial propeller speeds 

% Tune the nonlinear MIMO PID controller at CO in surge, sway, and yaw.
wn = diag([0.30 0.30 0.30]); % Natural frequencies (rad/s)
zeta = diag([0.50 0.50 1.00]); % Damping ratios
T_f = 30;                    % Time constant for the setpoint low-pass filter (s)

% Initialize the simulation state at CO.
eta = [5, 5, 0, deg2rad(5), deg2rad(2), 0]';  % Euler angles and positions
nu = [0, 0, 0, 0, 0, 0]';                     % Velocity vector
x = [H_CO_WL * nu; shiftPose(eta, r_CO_WL)];    % Plant state at the waterline

% Time vector initialization
t = 0:h:T_final;                % Time vector from 0 to T_final          
nTimeSteps = length(t);         % Number of time steps

% Octave can only use ALLOC = 0
if isoctave
    ALLOC = 0;
    disp('Control allocation in Octave works only for constant azimuth angles')
end

% Create a progress indicator
h_waitbar = waitbar(0, 'Processing...');    % Display a wait bar 
tic;  % Start a timer to measure the simulation's execution time

% ------------------------------------------------------------------------------
%% MAIN LOOP
% ------------------------------------------------------------------------------
simdata = zeros(nTimeSteps, 18); % Pre-allocate matrix for efficiency

for i = 1:nTimeSteps
   
   % Update the progress bar every 10 iterations
   if mod(i, 10) == 0
       elapsedTime = t(i) / T_final;
       waitbar(elapsedTime, h_waitbar, ...
           sprintf('Progress: %3.0f%%', 100*elapsedTime));
   end

   % Control logic based on the elapsed simulation time
   if t(i) > 50 
       eta_ref = [x_ref, y_ref, deg2rad(40)]'; % Change setpoint after 50 s
   end

   % Calculate control forces using the nonlinear MIMO PID controller
   tau = PIDnonlinearMIMO(eta, nu, eta_ref, M, wn, zeta, T_f, h); 

   % Determine thrust settings based on the selected allocation method
   if ALLOC == 0
       alpha_c = alpha_fixed;
       u_c = allocPseudoinverse(K_max, T_thr, eye(4), tau([1:2, 6]));
       u_c = sat(u_c, 1); % Enforce the rated RPM of each propeller
   else  % Constrained control allocation using dynamic optimization
       [alpha_c, u_c] = optimalAlloc(tau([1:2, 6]), lb, ub, alpha_old, ...
           u_old, l_x, l_y, K_max, h);
       alpha_old = alpha_c;  % Update for next iteration
       u_old = u_c;          % Update for next iteration
   end

   % Controls: ui = [ n_c(1) n_c(2) n_c(3) n_c(4) alpha_c(1) alpha_c(2) ]'
   u_c = n_max.^2 .* u_c;  % Scale control efforts to actual propeller speeds
   n_c = sign(u_c) .* sqrt(abs(u_c));  % Calculate each propeller's speed
   ui = [n_c; alpha_c];  

   % Store simulation results:
   simdata(i, :) = [eta', nu', ui'];  % Log data for later analysis

   % Integrate at the plant origin and recover the state at the selected CO.
   x = rk4(@osv, h, x, ui, Vc, betaVc, omega_powerBased);
   nu = H_WL_CO * x(1:6);
   eta = shiftPose(x(7:12), -r_CO_WL);
   
end

close(h_waitbar);  % Close the progress indicator

% ------------------------------------------------------------------------------
%% WAVE-FREQUENCY MOTION
% ------------------------------------------------------------------------------
eta = simdata(:,1:6);
nu = simdata(:,7:12);
eta_WF = zeros(nTimeSteps,6);
nu_WF = zeros(nTimeSteps,6);
show_WF = (environment.Hs ~= 0);

if show_WF
    [~, waveModel] = waveInitialization(vessel, environment, 'motion');
    Hinv = Hmtrx(craft_CO_shift_m(:));
    for i = 1:nTimeSteps
        nu_WL = H_CO_WL * nu(i,:)';
        [eta_WF_CG, nu_WF_CG, ~, ~, waveModel] = waveMotionRAO( ...
            t(i), waveModel, nu_WL(1), eta(i,6), beta_wave);

        % Shift from CG to CO. Map small BODY displacements and rotations
        % to NED positions and Euler-angle increments at the LF attitude.
        J = eulerang(eta(i,4), eta(i,5), eta(i,6));
        eta_WF(i,:) = (J * Hinv * eta_WF_CG)';
        nu_WF(i,:) = (Hinv * nu_WF_CG)';
    end
end

eta_total = eta + eta_WF;
nu_total = nu + nu_WF;

% ------------------------------------------------------------------------------
%% PLOTS
% ------------------------------------------------------------------------------
n1 = simdata(:,13);             % Propeller speeds (RPM)
n2 = simdata(:,14);
n3 = simdata(:,15);
n4 = simdata(:,16);

a1 = simdata(:,17);             % Propeller azimuth angles (rad)
a2 = simdata(:,18);

legendLocation = 'best';
if isoctave; legendLocation = 'northeast'; end

%% Position and attitude plots
figure(2); clf;
figure(gcf)
subplot(3,2,1)
h_total = plot(eta_total(:,2),eta_total(:,1),'Color',[0 0.4470 0.7410]);
if show_WF
    hold on
    h_lf = plot(eta(:,2),eta(:,1),'--','Color',[0.8500 0.3250 0.0980]);
    hold off
    legend([h_total h_lf],'LF + WF','LF','Location',legendLocation)
end
xlabel('East (m)')
ylabel('North (m)')
title('CO position (m)'),grid
subplot(3,2,2)
[h_total,h_lf] = plotMotion(t,eta(:,3),eta_total(:,3),show_WF);
if show_WF
    legend([h_total h_lf],'LF + WF','LF','Location',legendLocation)
end
xlabel('time (s)'),title('CO heave (m)'),grid
angle_names = {'Roll','Pitch'};
for j = 1:numel(angle_names)
    dof = 3 + j;
    subplot(3,2,2+j)
    [h_total,h_lf] = plotMotion(t,rad2deg(ssa(eta(:,dof))), ...
        rad2deg(ssa(eta_total(:,dof))),show_WF);
    if show_WF
        legend([h_total h_lf],'LF + WF','LF','Location',legendLocation)
    end
    xlabel('time (s)'),title([angle_names{j} ' angle (deg)']),grid
end
subplot(3,2,5:6)
[h_total,h_lf] = plotMotion(t,rad2deg(ssa(eta(:,6))), ...
    rad2deg(ssa(eta_total(:,6))),show_WF);
if show_WF
    legend([h_total h_lf],'LF + WF','LF','Location',legendLocation)
else
    legend(h_total,'LF','Location',legendLocation)
end
xlabel('time (s)'),title('Heading angle (deg)'),grid

set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',12)

%% Velocity plots
figure(3); clf;
figure(gcf)
subplot(3,3,1:3)
[h_total,h_lf] = plotMotion(t,hypot(nu(:,1),nu(:,2)), ...
    hypot(nu_total(:,1),nu_total(:,2)),show_WF);
if show_WF
    legend([h_total h_lf],'LF + WF','LF','Location',legendLocation)
end
xlabel('time (s)'),title('Speed (m/s)'),grid
linear_titles = {'Surge u (m/s)','Sway v (m/s)','Heave w (m/s)'};
angular_titles = {'Roll rate p (deg/s)','Pitch rate q (deg/s)','Yaw rate r (deg/s)'};
for j = 1:3
    subplot(3,3,3+j)
    plotMotion(t,nu(:,j),nu_total(:,j),show_WF);
    title(linear_titles{j}),grid

    subplot(3,3,6+j)
    plotMotion(t,rad2deg(nu(:,3+j)),rad2deg(nu_total(:,3+j)),show_WF);
    xlabel('time (s)'),title(angular_titles{j}),grid
end

set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',12)

%% Propeller plots
figure(4); clf;
figure(gcf)
subplot(311)
hold on;
plot(t,n1,'b','linewidth',1.5)
plot(t,n2,'r','linewidth',1.5)
plot([0,t(end)],[n_max(1),n_max(1)],'k','linewidth',1)
plot([0,t(end)],[-n_max(1),-n_max(1)],'k','linewidth',1)
plot([0,t(end)],[n_max(2),n_max(2)],'k','linewidth',1)
plot([0,t(end)],[-n_max(2),-n_max(2)],'k','linewidth',1)
hold off;
xlabel('time (s)'),title('Bow thrusters (RPM)'),grid
legend('n_1','n_2','Location',legendLocation)

subplot(312)
hold on;
h_n3 = plot(t,n3,'b','linewidth',1.5);
h_n4 = plot(t,n4,'r','linewidth',1.5);
plot([0,t(end)],[n_max(3),n_max(3)],'b--','linewidth',1)
plot([0,t(end)],[-n_max(3),-n_max(3)],'b--','linewidth',1)
plot([0,t(end)],[n_max(4),n_max(4)],'r--','linewidth',1)
plot([0,t(end)],[-n_max(4),-n_max(4)],'r--','linewidth',1)
hold off;
xlabel('time (s)'),title('Stern azimuth thrusters (RPM)'),grid
legend([h_n3 h_n4], 'n_3', 'n_4', 'Location',legendLocation)

subplot(313)
hold on;
plot(t,rad2deg(a1),'b','linewidth',1.5)
plot(t,rad2deg(a2),'r','linewidth',1.5)
plot([0,t(end)],rad2deg([az_max,az_max]),'k','linewidth',1)
plot([0,t(end)],rad2deg([-az_max,-az_max]),'k','linewidth',1)
hold off;
xlabel('time (s)'),title('Azimuuth angles (deg)'),grid
legend('\alpha_1','\alpha_2','Location',legendLocation)

set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',12)

end

function eta = shiftPose(eta, r)
% Shift the position to a point r metres away while keeping equilibrium heave.
eta(1:3) = eta(1:3) + Rzyx(eta(4), eta(5), eta(6)) * r;
eta(3) = eta(3) - r(3);
end

function [h_total,h_lf] = plotMotion(t, lf, total, show_WF)
% Use solid blue for total motion and dashed orange for LF.
h_total = plot(t,total,'Color',[0 0.4470 0.7410]);
h_lf = [];
if show_WF
    hold on
    h_lf = plot(t,lf,'--','Color',[0.8500 0.3250 0.0980]);
    hold off
end

end

% ------------------------------------------------------------------------------
%% DYNAMIC OPTIMIZATION
% ------------------------------------------------------------------------------
function [alpha_opt, u_opt] = ...
    optimalAlloc(tau, lb, ub, alpha_old, u_old, l_x, l_y, K_thr, h)
% Nonlinear control allocation using Fossen (2027, Section 15.1.4,
% Eqs. 15.36-15.37). The decision vector is [alpha; u; s] with two azimuth
% angles, four signed normalized squared propeller speeds, and three
% dimensionless slack components in surge, sway, and yaw.

% Intersect the absolute bounds with the rate limits at this sample.
previous = [alpha_old; u_old];
rate_max = [0.3; 0.3; 0.1; 0.1; 0.1; 0.1]; % Azimuth (rad/s) and thrust (1/s)
lb(1:6) = max(lb(1:6), previous - h * rate_max);
ub(1:6) = min(ub(1:6), previous + h * rate_max);

% Scale surge and sway by installed thrust and yaw by installed thrust
% times the corresponding lever arms.
thrust_max = diag(K_thr);
force_max = sum(thrust_max);
moment_max = hypot(l_x, l_y) * thrust_max;
tau_scale = [force_max; force_max; moment_max];
tau_scaled = tau ./ tau_scale;
tau_thr = @(q) (thrConfig({'T', 'T', q(1), q(2)}, l_x, l_y) ...
    * (K_thr * q(3:6))) ./ tau_scale;

% The previous actuator command and its current slack give a feasible start.
x0 = [previous; tau_scaled - tau_thr(previous)];
fun = @(x) objectiveFunction(x, previous);
nonlcon = @(x) forceBalance(x, tau_thr, tau_scaled);
options = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp');
x_opt = fmincon(fun, x0, [], [], [], [], lb, ub, nonlcon, options);

% Apply the hard bounds to the solver result and check its cost using the
% actual slack. The previous feasible command is available on failure.
command = previous;
if all(isfinite(x_opt(1:6)))
    candidate = min(max(x_opt(1:6), lb(1:6)), ub(1:6));
    if fun([candidate; tau_scaled - tau_thr(candidate)]) <= fun(x0)
        command = candidate;
    end
end
alpha_opt = command(1:2);
u_opt = command(3:6);

end

% ------------------------------------------------------------------------------
% Cost function
% ------------------------------------------------------------------------------
function cost = objectiveFunction(x, previous)

u = x(3:6);
s = x(7:9);
delta = x(1:6) - previous;

cost = norm(u)^2 + 1000 * norm(s)^2 ...
    + norm(delta(1:2))^2 + 0.1 * norm(delta(3:6))^2;

end

% ------------------------------------------------------------------------------
% Scaled force balance
% ------------------------------------------------------------------------------
function [c, ceq] = forceBalance(x, tau_thr, tau_scaled)

c = [];
ceq = tau_thr(x(1:6)) + x(7:9) - tau_scaled;

end
