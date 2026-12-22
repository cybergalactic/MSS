function SIMhydroVessel()
% The function simulates a selected WAMIT or Capytaine vessel model using
% power-based constant hydrodynamic matrices, 1st-order force RAOs, and
% second-order mean wave-drift coefficients. The
% control system can be chosen as a nonlinear MIMO PID controller for DP or a
% heading autopilot for transit. Vessel-specific defaults are defined by
% hydroVesselConfig.m and can be edited in the setup window between runs.
% waveForceRAO accumulates signed encounter phase during changes in speed
% and heading, consistent with Fossen (2027), Chapter 10.
% Preliminary simulations use the hydrodynamic reference as their CO:
% CG for MSS-Capytaine and the waterline for WAMIT.
%
% Reference:
%   Fossen, T. I. (2027). Handbook of Marine Craft Hydrodynamics and Motion
%   Control, 3rd ed., John Wiley & Sons Ltd., Chichester, UK.
%
% Author:    Thor I. Fossen
% Date:      2026-10-04
% Revisions:
%   2026-10-26: Accumulate signed encounter phase in waveForceRAO during
%               maneuvering, consistent with Chapter 10.
%   2026-11-14: Add second-order mean wave-drift loads.

plotFigures = cell(1, 6);
guiSIMhydroVessel(@runCase);

    function runCase(vessel, cfg)
        [t, simdata, environment, vessel] = simulateVessel(vessel, cfg);
        plotFigures = plotSIMhydroVessel(t, simdata, environment, plotFigures);
        modalFromMDG(vessel.M, vessel.D, vessel.G, 1);
        displayHydroData(vessel);
    end

end

function [t, simdata, environment, vessel] = simulateVessel(vessel, cfg)
clear PIDnonlinearMIMO headingAutopilot; % Clear persistent controller states
disp(['Vessel MAT-file: ', vessel.matFile]);
fprintf('Hydrodynamic reference: %s\n', hydrodynamicReference(vessel));

% ------------------------------------------------------------------------------
% Wave spectrum and force RAO initializations
% ------------------------------------------------------------------------------
environment = cfg.environment;
rng(1); % Reproducible stochastic wave realization
[environment, waveModel] = waveInitialization(vessel, environment);

% ------------------------------------------------------------------------------
% Compute power-based equivalent matrices and viscous damping:
%   Fossen, T. I. (2025). Maneuvering Coefficient Estimation from Frequency-
%   Dependent Added Mass and Damping: A Power-Based Approach. Ocean Engineering, 
%   341, 122494.
% ------------------------------------------------------------------------------
% The WAMIT tanker input omits the sway-yaw coupling m*xG. Recover it
% from the heave-pitch coupling -m*xG before assembling M and Minv.
if strcmpi(vessel.main.name,'tanker') && vessel.MRB(3,5) ~= 0 && ...
        vessel.MRB(2,6) == 0 && vessel.MRB(6,2) == 0
    vessel.MRB(2,6) = -vessel.MRB(3,5);
    vessel.MRB(6,2) = vessel.MRB(2,6);
end

if isfield(cfg.damping, 'T_1236')
    % Use time constants in surge, sway, heave, and yaw for underwater vehicles
    aperiodicDamping = cfg.damping.T_1236;
    delta_zeta = cfg.damping.delta_zeta_45;
else
    % Use time constants in surge, sway, and yaw for surface craft
    aperiodicDamping = cfg.damping.T_126;
    delta_zeta = cfg.damping.delta_zeta_345;
end
vessel = computeManeuveringModel(vessel, environment.w0, ...
    aperiodicDamping, delta_zeta, 0);

% ------------------------------------------------------------------------------
% Time vector initialization
% ------------------------------------------------------------------------------
t = 0:cfg.simulation.h:cfg.simulation.T_final; % Time vector, sampling time h
nextRAOtime = 0;                               % Next RAO update time
nTimeSteps = length(t);                        % Number of time steps

% ------------------------------------------------------------------------------
%% MAIN LOOP
% ------------------------------------------------------------------------------
simdata = zeros(nTimeSteps, 31); % Pre-allocate matrix for efficiency
x = [cfg.initial.nu; cfg.initial.eta]; % Initial state vector
tau_wave1 = zeros(6,1);
tau_wave2 = zeros(6,1);
waveElevation = 0;

for i = 1:nTimeSteps

    % Measurements
    nu = x(1:6);
    eta = x(7:12);

    % Control logic based on the elapsed simulation time
    if t(i) > cfg.control.setpointChangeTime
        cfg.control.dp.eta_ref = cfg.control.dp.eta_ref_after; % DP
        cfg.control.heading.psi_ref = cfg.control.heading.psi_ref_after; % Autopilot
    end

    switch cfg.control.mode

        case 'DPsystem'

            % Nonlinear MIMO PID controller for dynamic positioning (DP)
            tau = PIDnonlinearMIMO(...
                eta, nu, cfg.control.dp.eta_ref, diag(diag(vessel.M)), ...
                diag(cfg.control.dp.wn), diag(cfg.control.dp.zeta), ...
                cfg.control.dp.T_f, cfg.simulation.h);

        case 'headingAutopilot'

            % Heading autopilot PID controller
            tauN = headingAutopilot(eta(6), nu(6), ...
                cfg.control.heading.psi_ref, cfg.control.heading.r_max, ...
                vessel.M(6,6), cfg.control.heading.wn, ...
                cfg.control.heading.zeta, cfg.simulation.h);
            tau = [cfg.control.heading.tauX; 0; 0; 0; 0; tauN];

        otherwise
            error('Unsupported control system: %s', cfg.control.mode);

    end

    % 6-DOF first-order and mean-drift loads (update at the configured rate)
    if t(i) + 10*eps(max(1,t(i))) >= nextRAOtime
        U = hypot(nu(1), nu(2));
        [tau_wave1, waveElevation, waveModel] = waveForceRAO(t(i), waveModel, ...
            U, eta(6), environment.beta_wave);
        if waveModel.hasDriftRAO
            [tau_wave2, waveModel] = waveDriftRAO( ...
                waveModel, eta(6), environment.beta_wave);
        end

        nextRAOtime = (floor((t(i) + 10*eps(max(1,t(i)))) / ...
            cfg.RAO_update_period) + 1) * cfg.RAO_update_period;
    end

    % Save data for post-processing and plotting
    simdata(i, :) = [eta; nu; tau; tau_wave1; tau_wave2; waveElevation];

    % RK4 integration (k+1)
    tau_ext = tau + tau_wave1 + tau_wave2; % Sum of external forces
    x = rk4(@hydroVessel, cfg.simulation.h, x, tau_ext, vessel, ...
        environment.Vc, environment.betaVc);

end

end
