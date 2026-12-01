function results = SIMsurveyUSV()
% SIMsurveyUSV  Stationkeeping and gyroscopic roll damping in beam seas.
%
% Run SIMsurveyUSV to plot the gyro-off and gyro-on responses. Call
% results = SIMsurveyUSV() to return the results without opening figures.
% rollRMS gives the two RMS angles in radians. rollReductionPercent gives
% the percent reduction relative to gyro-off RMS over the common window.
% A zero gyro-off RMS gives an undefined percentage (NaN).
% The same long-crested realization supplies all six first-order loads
% from waveForceRAO at 90 degrees relative to the fixed reference heading.
% PIDnonlinearMIMO holds north, east and heading
% using generalized surge and sway forces and yaw moment at the CG.
% Use testSurveyUSVGyro for the separate calm-water corollary checks.
%
% Power-based hydrodynamics: Fossen (2025), Ocean Engineering 341, 122494.
% The gyro assembly, limits and sea state below are starting assumptions.

h = 0.01;                             % Integration and DP sample time (s)
t = (0:h:120)';
eta_ref = [0; 0; 0];                  % North (m), east (m), heading (rad)
beta_wave = eta_ref(3) + pi/2;        % Beam-sea propagation azimuth (rad)
wn_dp = diag([0.3, 0.3, 0.6]);        % DP natural frequencies (rad/s)
zeta_dp = eye(3);
T_f = 8;                              % DP setpoint filter time constant (s)

environment.Hs = 0.25;               % Significant wave height (m)
environment.w0 = 3.4;                % JONSWAP peak (rad/s)
environment.spectrumType = 'JONSWAP';
environment.spreadingFlag = false;
environment.numFreqIntervals = 128;
environment.numDirections = 1;

data = load(resolveHydroVesselFile('surveyUSV.mat'), 'vessel');
calibration = data.vessel.powerBased;
vessel = computeManeuveringModel(data.vessel, environment.w0, ...
    calibration.T_126, calibration.delta_zeta_345, 0);

% Use the manuscript's rotor geometry and illustrative assembly parameters.
rotor_mass = 60;
rotor_radii = [0.12, 0.24];
spin_speed = 8000 * 2*pi / 60;       % Rotor spin speed (rad/s)
gyro.K_g = 0.5 * rotor_mass * sum(rotor_radii.^2) * spin_speed;
gyro.I_g = 5;                        % Gimbal-axis inertia (kg m^2)
gyro.G_g = 80;                       % Gravity torque coefficient (N m)
gyro.B_g = 16;                       % Linear bearing damping (N m s/rad)
gyro.D_g = 4;                        % Quadratic bearing damping (N m s^2/rad^2)
gyro.K_coulomb = 0;                  % Coulomb torque (N m)
gyro.delta = 0;                      % Karnopp rate tolerance (rad/s)
gyro.alpha_max = deg2rad(60);        % Symmetric travel limit (rad)
gyro.tau_max = 300;                   % Symmetric precession torque limit (N m)

% Tune from the diagonal roll model and allow margin in the gain condition.
b = vessel.D(4,4);
zeta_roll = 0.25;
gyro.k = 2 * zeta_roll * sqrt(vessel.M(4,4) * vessel.G(4,4)) - b;
assert(gyro.k > 0, 'Choose a target roll damping ratio above the hull value.');
gyro.lambda = 0.6;
gain_bound = gyro.K_g^2 * (b + gyro.k) / (4*b*gyro.k);
gyro.K_v = 1.5 * gain_bound;

% Compute one fixed-heading, zero-speed wave realization for both runs.
saved_rng = rng;
restore_rng = onCleanup(@() rng(saved_rng));
rng(1);
[~, waveModel] = waveInitialization(vessel, environment, 'force');
clear restore_rng
wave_t = linspace(0, t(end), ceil(t(end) / 0.05) + 1)';
wave_samples = zeros(numel(wave_t), 7);
for i = 1:numel(wave_t)
    [tau_wave1, elevation, waveModel] = waveForceRAO( ...
        wave_t(i), waveModel, 0, eta_ref(3), beta_wave);
    wave_samples(i,:) = [elevation, tau_wave1'];
end
waves = interp1(wave_t, wave_samples, t);
tau_wave1 = waves(:,2:7);

gyro.enabled = false;
off = simulate(t, tau_wave1, vessel, gyro, eta_ref, wn_dp, zeta_dp, T_f);
gyro.enabled = true;
on = simulate(t, tau_wave1, vessel, gyro, eta_ref, wn_dp, zeta_dp, T_f);

n = min(numel(off.t), numel(on.t));
roll_rms = sqrt(mean([off.x(1:n,10), on.x(1:n,10)].^2, 1));
roll_reduction = NaN;
if roll_rms(1) > 0
    roll_reduction = 100 * (1 - roll_rms(2) / roll_rms(1));
end
results.t = t;
results.waveElevation = waves(:,1);
results.tau_wave1 = tau_wave1;       % Columns are surge through yaw.
results.gyroOff = off;
results.gyroOn = on;
results.rollRMS = roll_rms;          % [gyro-off, gyro-on] in radians
results.rollReductionPercent = roll_reduction;
results.vessel = vessel;
results.gyro = gyro;

if nargout == 0
    fprintf('Roll RMS over %.1f s, gyro off/on: %.2f / %.2f deg.\n', ...
        t(n), rad2deg(roll_rms));
    fprintf('RMS roll reduction: %.1f%%.\n', roll_reduction);
    fprintf('Peak gimbal excursion: %.1f deg. Peak applied torque: %.1f N m.\n', ...
        max(abs(rad2deg(on.x(:,13)))), max(abs(on.tauApplied)));
    limited = abs(on.tauCommand) > gyro.tau_max;
    fprintf('Torque limited at %.2f%% of samples.\n', 100 * mean(limited));

    figure('Name', 'surveyUSV beam-sea stationkeeping');
    subplot(3,1,1);
    plot(off.t(1:n), rad2deg(off.x(1:n,10)), ...
         on.t(1:n), rad2deg(on.x(1:n,10)), 'LineWidth', 1.2);
    ylabel('Roll (deg)'); legend('Gyro off', 'Gyro on'); grid on;
    subplot(3,1,2);
    plot(on.t, rad2deg(on.x(:,13)), 'LineWidth', 1.2);
    ylabel('Gimbal angle (deg)'); grid on;
    subplot(3,1,3);
    plot(on.t, on.tauCommand, '--', on.t, on.tauApplied, 'LineWidth', 1.2);
    ylabel('Precession torque (N m)');
    xlabel('Time (s)'); legend('Commanded', 'Applied'); grid on;
end

end

function run = simulate(t, tau_wave1, vessel, gyro, eta_ref, wn, zeta, T_f)
clear PIDnonlinearMIMO;              % Reset the integrator for each run.
h = t(2) - t(1);
x = zeros(14, 1);
x([7 8 12]) = eta_ref;
state = zeros(numel(t), 14);
torque = zeros(numel(t), 2);
dp_load = zeros(numel(t), 6);
last = numel(t);
limit_reached = false;
for i = 1:numel(t)
    if abs(x(13)) >= gyro.alpha_max
        % End the run at the first detected crossing. Stop impacts are
        % outside the dynamics used here.
        warning('SIMsurveyUSV:TravelLimit', ...
            'Gimbal travel limit reached near t = %.2f s.', t(i));
        last = i - 1;
        limit_reached = true;
        break;
    end

    tau_dp = PIDnonlinearMIMO(x(7:12), x(1:6), eta_ref, vessel.M, ...
        wn, zeta, T_f, h);
    tau_ext = tau_dp + tau_wave1(i,:)';
    [~, commanded, applied] = surveyUSV(x, tau_ext, vessel, gyro);
    state(i,:) = x';
    torque(i,:) = [commanded, applied];
    dp_load(i,:) = tau_dp';
    if i < numel(t)
        x = rk4(@surveyUSV, h, x, tau_ext, vessel, gyro);
    end
end

run.t = t(1:last);
run.x = state(1:last,:);
run.tauCommand = torque(1:last,1);
run.tauApplied = torque(1:last,2);
run.dpLoad = dp_load(1:last,:);
run.travelLimitReached = limit_reached;

end
