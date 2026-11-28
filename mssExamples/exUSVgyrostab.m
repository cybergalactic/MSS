function results = exUSVgyrostab()
% exUSVgyrostab compares roll motion with a locked and an active gyro.
% Run exUSVgyrostab to plot roll, yaw and gimbal angle for one sea state.
% The default uses the paper's JONSWAP case at Hs = 0.20 m, a 3.4 rad/s peak,
% 120 deg relative wave heading, and three times the nominal roll gain.
% Edit the parameters below to generate another case. Assign the return
% value to obtain the traces and roll RMS values in degrees without plots.
% The active run stops at the gimbal travel limit, leaving RMS results NaN
% for that case.
%
% The survey USV uses the 6-DOF hull model and DP controller from
% SIMhydroVessel, augmented with a single-gimbal gyrostabilizer. Both runs
% use identical first-order wave loads evaluated at the stationkeeping
% heading and zero forward speed. The MAT-file includes the installed gyro
% mass and inertia in both configurations.
%
% References:
%   Fossen, T. I. (Submitted). Global asymptotic stability of nonlinear gyro
%   precession control for marine craft roll damping. Submitted to
%   Ocean Engineering.
%
% Author:    Thor I. Fossen
% Date:      2026-11-28

% ------------------------------------------------------------------------------
%% SIMULATION PARAMETERS
% ------------------------------------------------------------------------------
% Simulation and stationkeeping parameters
h = 0.01;                       % Integration and DP sample time (s)
T_final = 120;                  % Simulation duration (s)
rmsStart = 30;                  % Roll RMS evaluation starts here (s)
plotDuration = T_final;         % Time shown in the motion plots (s)
waveSeed = 1;
dp.etaRef = [0; 0; 0];          % North (m), east (m), heading (rad)
dp.wn = diag([0.3 0.3 0.6]);    % DP natural frequencies (rad/s)
dp.zeta = eye(3);
dp.T_f = 8;                     % DP setpoint filter time constant (s)

% Long-crested sea and PM weighting for the equivalent hull matrices
environment.Hs = 0.20;          % Significant wave height (m)
environment.w0 = 3.4;           % JONSWAP peak frequency (rad/s)
environment.beta_wave = dp.etaRef(3) + deg2rad(120); % Bow-quarter seas
environment.spectrumType = 'JONSWAP';
environment.spreadingFlag = false;
environment.numFreqIntervals = 128;
environment.numDirections = 1;
environment.Vc = 0;             % Horizontal current speed (m/s)
environment.betaVc = 0;         % Current azimuth (rad, NED)
pmPeak = 3.4;                   % Peak of the PM weighting spectrum (rad/s)

% Gyrostabilizer parameters
rotorMass = 60;                 % Rotor mass (kg)
rotorRadii = [0.12 0.24];       % Inner and outer rotor radii (m)
spinRate = 8000 * 2*pi/60;      % Rotor spin rate (rad/s)
gyro.K_g = 0.5 * rotorMass * sum(rotorRadii.^2) * spinRate;
gyro.I_g = 5;                   % Precession inertia (kg m^2)
gyro.G_g = 80;                  % Gravity torque coefficient (N m)
gyro.B_g = 16;                  % Linear bearing damping
gyro.D_g = 4;                   % Quadratic bearing damping
gyro.lambda = 0.6;              % Gimbal recentering rate (1/s)
gyro.alphaMax = deg2rad(60);    % Symmetric gimbal travel limit
gyro.tauMax = 1000;             % Symmetric precession torque limit (N m)
targetRollZeta = 0.25;          % Nominal roll damping ratio at centered gimbal
rollGainScale = 3;              % Scale the nominal roll gain with K_v fixed

data = load(resolveHydroVesselFile('surveyUSV.mat'), 'vessel');
pb = data.vessel.powerBased;
% Convert the desired spectral peak to the parameter in Fossen (2025), Eq. (7).
pmFrequency = pmPeak / (4 * 0.74 / 5)^(1/4);
vessel = computeManeuveringModel(data.vessel, pmFrequency, ...
    pb.T_126, pb.delta_zeta_345, 0);
vessel.kappa_4 = pb.nonlinear_456(1);
vessel.kappa_5 = pb.nonlinear_456(2);
vessel.kappa_6 = pb.nonlinear_456(3);

b = vessel.D(4,4);
nominalK = 2 * targetRollZeta * sqrt(vessel.M(4,4) * vessel.G(4,4)) - b;
assert(b > 0 && nominalK > 0 && rollGainScale > 0, ...
    'Choose positive roll damping and a target above the hull damping ratio.');
gyro.k = rollGainScale * nominalK;
gyro.K_v = 1.5 * gyro.K_g^2 * (b + nominalK) / (4 * b * nominalK);

% ------------------------------------------------------------------------------
%% GENERATE ONE REPRODUCIBLE WAVE REALIZATION
% ------------------------------------------------------------------------------
t = (0:h:T_final)';
savedRng = rng;
restoreRng = onCleanup(@() rng(savedRng));
rng(waveSeed, 'twister');
[environment, waveModel] = waveInitialization(vessel, environment, 'force');
clear restoreRng

waves = zeros(numel(t), 7);
for j = 1:numel(t)
    [tauWave, elevation, waveModel] = waveForceRAO(t(j), ...
        waveModel, 0, dp.etaRef(3), environment.beta_wave);
    waves(j,:) = [elevation tauWave'];
end

% ------------------------------------------------------------------------------
%% RUN THE SAME LOOP WITH GYRO LOCKED, THEN WITH CONTROLLER ACTIVE
% ------------------------------------------------------------------------------
off = simulate(t, h, waves(:,2:7), vessel, environment, dp, gyro, false);
on  = simulate(t, h, waves(:,2:7), vessel, environment, dp, gyro, true);

evaluation = t >= rmsStart;
rollRMS = [NaN NaN];
reduction = NaN;

if ~on.travelLimitReached && any(evaluation)
    rollRMS = sqrt(mean(rad2deg([off.x(evaluation,10), on.x(evaluation,10)]).^2, 1));
    
    if rollRMS(1) > 0
        reduction = 100 * (1 - rollRMS(2) / rollRMS(1));
    end
end

results = struct('gyroOff', off, 'gyroOn', on, 'rollRMS', rollRMS, ...
    'rollReductionPercent', reduction, 't', t, 'waveElevation', waves(:,1), ...
    'waveLoads', waves(:,2:7), 'environment', environment, 'vessel', vessel, ...
    'gyro', gyro);

if nargout == 0

    if isfinite(reduction)
        fprintf('Roll RMS over %.0f–%.0f s, gyro off/on: %.2f / %.2f deg\n', ...
            t(find(evaluation,1)), t(end), rollRMS);
        fprintf('Roll RMS reduction: %.1f%%\n', reduction);
    end

    fprintf('Peak gimbal excursion: %.1f deg. Peak applied torque: %.1f N m\n', ...
        max(abs(rad2deg(on.x(:,13)))), max(abs(on.tauApplied)));
    plotMotions(off, on, gyro.alphaMax, plotDuration, rmsStart, reduction);
end

end

% ------------------------------------------------------------------------------
%% SIMULATION LOOP
% ------------------------------------------------------------------------------
function run = simulate(t, h, waveLoads, vessel, environment, dp, gyro, gyroEnabled)

clear PIDnonlinearMIMO;          % Reset the DP controller for each run.
x = zeros(14,1);                % [nu; eta; gimbal angle; gimbal rate]
x([7 8 12]) = dp.etaRef;
trace = zeros(numel(t), 14);
torque = zeros(numel(t), 2);
last = numel(t);
travelLimitReached = false;

for j = 1:numel(t)
    
    if abs(x(13)) >= gyro.alphaMax
        warning('exUSVgyrostab:TravelLimit', ...
            'Gimbal travel reached its limit near t = %.2f s.', t(j));
        last = j - 1;
        travelLimitReached = true;
        break;
    end

    tauDP = PIDnonlinearMIMO(x(7:12), x(1:6), dp.etaRef, vessel.M, ...
        dp.wn, dp.zeta, dp.T_f, h);
    tauExt = tauDP + waveLoads(j,:)';
    [~, torque(j,1), torque(j,2)] = hullWithGyro(x, tauExt, vessel, ...
        environment.Vc, environment.betaVc, gyro, gyroEnabled);
    trace(j,:) = x';

    if j < numel(t)
        x = rk4(@hullWithGyro, h, x, tauExt, vessel, ...
            environment.Vc, environment.betaVc, gyro, gyroEnabled);
    end
end

run = struct('t', t(1:last), 'x', trace(1:last,:), ...
    'tauCommand', torque(1:last,1), 'tauApplied', torque(1:last,2), ...
    'travelLimitReached', travelLimitReached);

end

% ------------------------------------------------------------------------------
%% USV HULL WITH GYRO
% ------------------------------------------------------------------------------
function [xdot, tauCommand, tauApplied] = hullWithGyro(x, tauExt, vessel, ...
    Vc, betaVc, gyro, gyroEnabled)

alpha = x(13);
v = x(14);
p = x(4);
c = cos(alpha);

if gyroEnabled
    tauExt(4) = tauExt(4) - gyro.K_g * c * v;
end

hullDot = hydroVessel(x(1:12), tauExt, vessel, Vc, betaVc);
gimbalDot = zeros(2,1);
tauCommand = 0;
tauApplied = 0;

if gyroEnabled
    % Roll-rate feedback with gimbal recentering and viscous bearing friction.
    sigma = (gyro.k / gyro.K_g) * c * p;
    sigmaDot = (gyro.k / gyro.K_g) * (c * hullDot(4) - p * v * sin(alpha));
    vDesired = sigma - gyro.lambda * alpha;
    d = gyro.B_g + gyro.D_g * abs(v);
    gravity = gyro.G_g * sin(alpha);
    tauCommand = gyro.I_g * (sigmaDot - gyro.lambda * v) ...
        + d * vDesired + gravity - gyro.K_v * (v - vDesired);
    tauApplied = sat(tauCommand, gyro.tauMax);
    gimbalDot = [v; (gyro.K_g * c * p + tauApplied - gravity - d * v) / gyro.I_g];
end

xdot = [hullDot; gimbalDot];
end

% ------------------------------------------------------------------------------
%% PLOT MOtIONS
% ------------------------------------------------------------------------------
function plotMotions(off, on, alphaMax, plotDuration, rmsStart, reduction)

timeLimit = min(plotDuration, off.t(end));
figure('Name', 'Survey USV gyrostabilization', 'NumberTitle', 'off');
subplot(3,1,1);
plot(off.t, rad2deg(off.x(:,10)), 'r-', on.t, rad2deg(on.x(:,10)), ...
    'b-', 'LineWidth', 1.4);
ylabel('Roll (deg)');

if isfinite(reduction)
    title(sprintf('Roll RMS reduction %.1f%% (%g–%g s)', reduction, ...
        rmsStart, off.t(end)));
else
    title('Roll RMS reduction unavailable');
end

legend('Gyro off', 'Gyro on', 'Location', 'best');
xlim([0 timeLimit]);
grid on;

subplot(3,1,2);
plot(off.t, rad2deg(off.x(:,12)), 'r-', on.t, rad2deg(on.x(:,12)), 'b-', ...
    'LineWidth', 1.4);
ylabel('Yaw (deg)');
xlim([0 timeLimit]);
grid on;

subplot(3,1,3);
plot(on.t, rad2deg(on.x(:,13)), 'b-', 'LineWidth', 1.4);
hold on;
limit = rad2deg(alphaMax);
plot([0 timeLimit], [limit limit], 'k:', [0 timeLimit], [-limit -limit], 'k:');
ylabel('Gimbal (deg)');
xlabel('Time (s)');
xlim([0 timeLimit]);
grid on;

end
