function SIMsurveyUSV()
% SIMsurveyUSV  Stationkeeping and gyroscopic roll damping in beam seas.
% Run SIMsurveyUSV to plot the gyro-off and gyro-on responses. The reported
% reduction compares the roll RMS values over the common time interval.
% The same long-crested realization supplies all six first-order loads
% from waveForceRAO at 90 degrees relative to the fixed reference heading.
% Following Fossen (2027), eta, nu, M and the logged loads refer to CO.
% The suffix _CG identifies quantities referred to CG. The hull and gyro 
% equations are integrated at CG using the Capytaine data.
%
% Author:    Thor I. Fossen
% Date:      2026-12-04

data = load(resolveHydroVesselFile('surveyUSV.mat'), 'vessel');
vessel = data.vessel;

% ------------------------------------------------------------------------------
%% USER INPUTS
% ------------------------------------------------------------------------------
% Select the coordinate origin (CO) for GNC. MSS-Capytaine exports the model
% about CG, so vessel.r_bG = zeros(3,1). CO_shift points from the selected
% CO to the exported CO in forward-starboard-down (FSD) body axes (m).
%
% For the Survey USV, vessel.main.CG is measured from the geometry origin
% at midships on the design waterline. Use CO_shift = zeros(3,1) to select CG.
CO_shift = vessel.main.CG(:);         % Select the geometry origin
r_bG = vessel.r_bG(:) + CO_shift;     % Vector from selected CO to CG (m)
r_bB = vessel.r_bB(:) + CO_shift;     % Vector from selected CO to CB (m)

h = 0.01;                             % Integration and DP sample time (s)
t = (0:h:120)';
nTimeSteps = length(t);
eta_ref = [0; 0; 0];                  % CO north (m), east (m), heading (rad)
beta_wave = eta_ref(3) + pi/2;        % Beam-sea propagation azimuth (rad)
wn_dp = diag([0.3, 0.3, 0.6]);        % DP natural frequencies (rad/s)
zeta_dp = eye(3);
T_f = 8;                              % DP setpoint filter time constant (s)

environment.Hs = 0.25;                % Significant wave height (m)
environment.w0 = 3.4;                 % JONSWAP peak (rad/s)
environment.spectrumType = 'JONSWAP';
environment.spreadingFlag = false;
environment.numFreqIntervals = 128;
environment.numDirections = 1;

calibration = vessel.powerBased;
vessel = computeManeuveringModel(vessel, environment.w0, ...
    calibration.T_126, calibration.delta_zeta_345, 0);

% System inertia matrix in the CO
% nu_CG = H * nu and tau = H' * tau_CG.
H = Hmtrx(r_bG);
Hinv = Hmtrx(-r_bG);
M = H' * vessel.M * H;   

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
gyro.tau_max = 300;                  % Symmetric precession torque limit (N m)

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
    [tau_wave1_CG, elevation, waveModel] = waveForceRAO( ...
        wave_t(i), waveModel, 0, eta_ref(3), beta_wave);
    wave_samples(i,:) = [elevation, tau_wave1_CG'];
end
waves = interp1(wave_t, wave_samples, t);
tau_wave1_CG = waves(:,2:7);
tau_wave1 = tau_wave1_CG * H;
waveElevation = waves(:,1);

% ------------------------------------------------------------------------------
%% MAIN LOOP
% ------------------------------------------------------------------------------
% Use the initial lever arm in NED to start CO at the DP setpoint with zero
% heave. The CG heave state is relative to hydrostatic equilibrium.
r_nG_initial = Rzyx(0, 0, eta_ref(3)) * r_bG;

for k = 1:2
    
    gyro.enabled = (k == 2);      % Run with the gyro off, then on.
    clear PIDnonlinearMIMO;       % Reset the DP integrator for each run.
    x_CG = zeros(14,1);
    x_CG([7 8 12]) = eta_ref;
    simdata = zeros(nTimeSteps,29);
    last = nTimeSteps;

    for i = 1:nTimeSteps

        if abs(x_CG(13)) >= gyro.alpha_max
            % Stop at the first detected crossing of the gimbal travel limit.
            warning('SIMsurveyUSV:TravelLimit', ...
                'Gimbal travel limit reached near t = %.2f s.', t(i));
            last = i - 1;
            break;
        end

        % Position and velocity at CO for the DP controller and simdata.
        nu = Hinv * x_CG(1:6);
        eta = x_CG(7:12);
        R = Rzyx(eta(4), eta(5), eta(6));
        eta(1:3) = eta(1:3) + (r_nG_initial - R * r_bG);
        tau_dp = PIDnonlinearMIMO(eta, nu, eta_ref, M, wn_dp, zeta_dp, T_f, h);

        % Shift the DP wrench to CG before adding the Capytaine wave loads.
        tau_ext_CG = Hinv' * tau_dp + tau_wave1_CG(i,:)';
        [~, tau_cmd, tau_p] = surveyUSV(x_CG, tau_ext_CG, vessel, gyro);
        simdata(i,:) = [nu', eta', x_CG(13:14)', tau_cmd, tau_p, tau_dp', ...
            tau_wave1(i,:), waveElevation(i)];

        x_CG = rk4(@surveyUSV, h, x_CG, tau_ext_CG, vessel, gyro);
    end

    if gyro.enabled
        simdata_on = simdata(1:last,:);
    else
        simdata_off = simdata(1:last,:);
    end

end

% ------------------------------------------------------------------------------
%% PLOTS
% ------------------------------------------------------------------------------
% simdata = [nu, eta, alpha, v_gimbal, tau_cmd, tau_p, tau_dp, tau_wave1, waveElevation]
phi_off = simdata_off(:,10);
phi_on = simdata_on(:,10);
alpha = simdata_on(:,13);
tau_cmd = simdata_on(:,15);
tau_p = simdata_on(:,16);
t_on = t(1:length(phi_on));

n = min(length(phi_off), length(phi_on));
roll_rms = sqrt(mean([phi_off(1:n), phi_on(1:n)].^2, 1));
roll_reduction = NaN;

if roll_rms(1) > 0
    roll_reduction = 100 * (1 - roll_rms(2) / roll_rms(1));
end

fprintf('Roll RMS over %.1f s, gyro off/on: %.2f / %.2f deg.\n', ...
    t(n), rad2deg(roll_rms));
fprintf('RMS roll reduction: %.1f%%.\n', roll_reduction);
fprintf('Peak gimbal excursion: %.1f deg. Peak applied torque: %.1f N m.\n', ...
    max(abs(rad2deg(alpha))), max(abs(tau_p)));
limited = abs(tau_cmd) > gyro.tau_max;
fprintf('Torque limited at %.2f%% of samples.\n', 100 * mean(limited));

figure('Name', 'surveyUSV beam-sea stationkeeping');
subplot(3,1,1);
plot(t(1:n), rad2deg(phi_off(1:n)), t(1:n), rad2deg(phi_on(1:n)), 'LineWidth', 1.2);
ylabel('Roll (deg)'); legend('Gyro off', 'Gyro on'); grid on;
subplot(3,1,2);
plot(t_on, rad2deg(alpha), 'LineWidth', 1.2);
ylabel('Gimbal angle (deg)'); grid on;
subplot(3,1,3);
plot(t_on, tau_cmd, '--', t_on, tau_p, 'LineWidth', 1.2);
ylabel('Precession torque (N m)');
xlabel('Time (s)'); legend('Commanded', 'Applied'); grid on;

end
