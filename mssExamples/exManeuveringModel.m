function exManeuveringModel()
% Compare the Cummins (1962) equation with the equivalent maneuvering model
% of Fossen (2025) in one response window per vessel. First-order force RAOs
% provide the wave loads for both models. The approximation uses constant
% equivalent added mass and damping matrices computed as
%
%   A_eq = ∫ A_U(ω) S_N(ω) dω
%   B_eq = ∫ B_U(ω) S_N(ω) dω
%
% where
%
%   S(ω)                 : Pierson–Moskowitz spectrum, Fossen (2025), Eq. (7)
%   S_N(ω) = S(ω) / m_0  : Normalized wave spectrum
%   m_0 = ∫ S(ω) dω      : Zero spectral moment
%   A_U(ω) and B_U(ω)    : Added mass and damping matrices at speed U
%
% Both models are excited by the same JONSWAP wave loads.
%
% The integrals are evaluated numerically using trapezoidal integration.
% This ensures that the kinetic energy and power dissipation properties
% of the frequency-dependent system are preserved in the equivalent
% constant matrices.
%
% Each response subplot reports the signed relative difference in standard
% deviation after the radiation-memory window has elapsed.
% STD vs. Cummins (%) = 100 * (STD_approximation / STD_Cummins - 1).
% This compares the size of the fluctuations about each response's own mean.
%
% References:
%   Cummins, W. E. (1962). The impulse response function and ship motions.
%     Schiffstechnik, 9(47), 101–109.
%
%   Fossen, T. I. (2025). Maneuvering Coefficient Estimation from Frequency-
%     Dependent Added Mass and Damping: A Power-Based Approach.
%     Ocean Engineering, 341, 122494.
%
% Author:    Thor I. Fossen
% Date:      2025-03-10
% Revisions:
%   2026-10-28 Keep infinite-frequency limits out of the Cummins integration
%              grid and use the stored limits separately when available.
%              Use MSS-Capytaine generated MAT-files for hydrodynamic
%              computations.

close all;
compareVessel(1); % Supply vessel
compareVessel(2); % S175 container ship
compareVessel(3); % Tanker
end

function compareVessel(vesselChoice)
rng(1); % Set random generator seed to 1 when generating stochastic waves

% ------------------------------------------------------------------------------
%% SIMULATOR CONFIGURATION
% ------------------------------------------------------------------------------
h  = 0.05; % Sampling time (s)
T_final = 300; % Final simulation time (s)
T_memory = 50; % Radiation-memory duration (s)

switch vesselChoice
    case 1
        load supply;
        vesselType = 'Supply Vessel';
        U = vessel.velocities(1); % Zero speed (m/s)
    case 2
        % Preserve the speed-dependent ShipX data used by this example.
        load s175_speedDependent;
        vesselType = 'S175 Container Ship';
        vel_idx = 3; % vessel.velocities = [0 2.5722 5.1444 7.7167 10.2889]
        if numel(vessel.velocities) < vel_idx || ...
                size(vessel.A,4) < vel_idx || ...
                size(vessel.B,4) < vel_idx || size(vessel.C,4) < vel_idx
            error('exManeuveringModel:MissingSpeedData', ...
                'The S175 example requires speed case %d in velocities, A, B and C.', ...
                vel_idx);
        end
        U = vessel.velocities(vel_idx);        % U = 5.144  (m/s)
        vessel.A = vessel.A(:,:,:,vel_idx);
        vessel.B = vessel.B(:,:,:,vel_idx);
        vessel.C = vessel.C(:,:,:,vel_idx);
    case 3
        load(resolveHydroVesselFile('tanker.mat'), 'vessel');
        vesselType = 'Tanker';
        U = vessel.velocities(1); % Zero speed (m/s)
end
fprintf('Loaded the %s at %.2f m/s\n', vesselType, U);
T_126 = vessel.powerBased.T_126; % Stored default time constants (s)
delta_zeta_345 = vessel.powerBased.delta_zeta_345;

psi = 0; % Heading angle (rad)
beta_wave = deg2rad(135); % Wave direction, 0 for following sea, 180 for head sea
numFreqIntervals = 100; % Resolve the JONSWAP peak over the automatic wave band

% Sea state
Hs = 3;         % Significant wave height (m)
omega_p = 1.0;  % JONSWAP excitation peak and PM weighting parameter (rad/s)

% Spectrum for wave excitation through the force RAOs.
spectrumType = 'JONSWAP';

% Time vector from 0 to T_final
t = 0:h:T_final;
nTimeSteps = length(t);
memorySamples = find(t <= T_memory, 1, 'last');

% Initialize a wave spectrum with one direction and the force-RAO model.
% Keep the zero-speed force RAOs; U enters the wave encounter relation.
environment.Hs = Hs;
environment.w0 = omega_p;
environment.spectrumType = spectrumType;
environment.spreadingFlag = false;
environment.numFreqIntervals = numFreqIntervals;
environment.numDirections = 1;
[environment, waveModel] = waveInitialization(vessel, environment);

% 6-DOF generalized wave forces using first-order force RAOs
waveData = zeros(nTimeSteps,6);
for i = 1:nTimeSteps
    [tau_wave1, ~, waveModel] = waveForceRAO(t(i), waveModel, ...
        U, psi, beta_wave);
    waveData(i,:) = tau_wave1';
end

% ------------------------------------------------------------------------------
%% Compute Aeq and Beq
% ------------------------------------------------------------------------------
% Use the fixed PM frequency parameter. Speed affects the wave encounter phase.
% Viscous damping Bv is computed by computeManeuveringModel.m.
vessel = computeManeuveringModel(vessel, omega_p, T_126, delta_zeta_345, 0);
Bv_baseline = vessel.powerBased.Bv; % Shared by both comparison methods

% ------------------------------------------------------------------------------
%% Compute Cummins and Maneuvering Model Responses
% ------------------------------------------------------------------------------
% MSS stores the infinite-frequency radiation solution at the marker 10.
% Retain a genuine zero-frequency solution, but never interpolate through
% the infinity marker as if it were a physical frequency.
allFreqs = vessel.freqs(:);
infIdx = find(abs(allFreqs - 10) < 10*eps(10), 1);
finiteIdx = isfinite(allFreqs) & abs(allFreqs - 10) >= 10*eps(10);
freqs = allFreqs(finiteIdx);
if numel(freqs) < 2 || any(freqs < 0) || any(diff(freqs) <= 0)
    error('At least two increasing, nonnegative finite radiation frequencies are required.');
end
if isempty(infIdx)
    % ShipX has no exact limiting solution. Preserve the example's
    % approximation using A and B at the highest available frequency.
    limitIdx = find(finiteIdx, 1, 'last');
else
    limitIdx = infIdx;
end
nFreqInterp = 200;
freqs_uniform = linspace(min(freqs), max(freqs), nFreqInterp)';

% Initialize storage for all DOFs
eta_cummins = zeros(nTimeSteps,6);  % Displacement (Cummins)
eta_eq = zeros(nTimeSteps,6);       % Displacement (Aeq-Beq)
eta_dot = zeros(nTimeSteps,6);      % Velocity (Cummins)
eta_ddot = zeros(nTimeSteps,6);     % Acceleration (Cummins)
eta_dot_eq = zeros(nTimeSteps,6);   % Velocity (Maneuvering)
A_eq = zeros(6,1);
B_eq = zeros(6,1);
Bv = diag(Bv_baseline);

for DOF = 1:6
    A_eq(DOF) = vessel.powerBased.A_eq(DOF,DOF);
    B_eq(DOF) = vessel.powerBased.B_eq(DOF,DOF);

    B_w = squeeze(vessel.B(DOF,DOF,finiteIdx,1));
    B_interp = interp1(freqs, B_w, freqs_uniform, 'pchip');
    A_inf = vessel.A(DOF,DOF,limitIdx,1);
    B_inf = vessel.B(DOF,DOF,limitIdx,1);

    % Compute Memory Kernel K(t)
    K = zeros(nTimeSteps, 1);
    df = freqs_uniform(2) - freqs_uniform(1);
    for k = 1:memorySamples
        K(k) = (2/pi) * sum((B_interp-B_inf) .* cos(freqs_uniform * t(k))) * df;
    end

    % Cummins Equation
    M = vessel.MRB(DOF,DOF) + A_inf;
    C = vessel.C(DOF,DOF);
    F_ext = waveData(:,DOF);
    eta_dof = zeros(nTimeSteps,1); % Temporary DOF result

    for k = 2:nTimeSteps-1
        % Include one zero-kernel endpoint beyond the memory window to
        % preserve trapezoidal integration. Uniform time steps permit
        % direct kernel indexing instead of interpolation at every step.
        firstHistory = max(1, k-memorySamples);
        tau = t(firstHistory:k);
        K_lags = K(k-firstHistory+1:-1:1);
        memory_effect = trapz(tau(:), ...
            K_lags(:) .* eta_dot(firstHistory:k,DOF));
        eta_ddot(k,DOF) = (F_ext(k) -  C * eta_dof(k) - memory_effect ...
            - (B_inf + Bv(DOF)) * eta_dot(k,DOF)) / M;
        eta_dot(k+1,DOF) = eta_dot(k,DOF) + h * eta_ddot(k,DOF);
        eta_dof(k+1) = eta_dof(k) + h * eta_dot(k+1,DOF);
    end
    eta_cummins(:,DOF) = eta_dof(1:length(t));

    % Maneuvering approximation using A_eq and B_eq
    M_eq = vessel.MRB(DOF,DOF) + A_eq(DOF);
    A_sys = [0 1;
            -C/M_eq  -(B_eq(DOF)+Bv(DOF))/M_eq];
    B_sys = [0;
            1/M_eq];
    C_sys = [1 0];
    D_sys = 0;

    % Exact ZOH discretization
    Aug = [A_sys B_sys;
           0     0     0];
    Phi = expm(Aug*h);

    Ad = Phi(1:2,1:2);
    Bd = Phi(1:2,3);

    % Initial [position; velocity] for this DOF
    xk = [0, 0]';
    eta_eq(1,DOF) = xk(1);
    eta_dot_eq(1,DOF) = xk(2);

    for k = 2:nTimeSteps-1
        xk = Ad*xk + Bd*F_ext(k);
        eta_eq(k+1,DOF) = xk(1);
        eta_dot_eq(k+1,DOF) = xk(2);
    end

end

% Convert angles to degrees for DOFs 4–6
eta_cummins(:,4:6) = rad2deg(eta_cummins(:,4:6));
eta_eq(:,4:6) = rad2deg(eta_eq(:,4:6));
eta_dot(:,4:6) = rad2deg(eta_dot(:,4:6));
eta_dot_eq(:,4:6) = rad2deg(eta_dot_eq(:,4:6));

% ------------------------------------------------------------------------------
%% Plot Results
% ------------------------------------------------------------------------------
figureName = sprintf('%s at %.2f m/s | STD from %g s', vesselType, U, T_memory);
responseFigure = figure('Name', figureName, 'NumberTitle', 'off', 'WindowStyle', 'normal');

% Mapping of DOFs to subplot positions
velDOFs = [1 2 6];          % velocities → left column
posDOFs = [3 4 5];          % positions  → right column
responseTitles = {'Surge velocity (m/s)', 'Sway velocity (m/s)', ...
    'Vertical (heave) position (m)', 'Roll angle (deg)', ...
    'Pitch angle (deg)', 'Yaw velocity (deg/s)'};

% Compare responses after the initial radiation-memory window.
comparisonSamples = t >= T_memory;
reference = eta_cummins(comparisonSamples,:);
reference(:,velDOFs) = eta_dot(comparisonSamples,velDOFs);
approximation = eta_eq(comparisonSamples,:);
approximation(:,velDOFs) = eta_dot_eq(comparisonSamples,velDOFs);

stdCummins = std(reference, 1, 1);
stdApproximation = std(approximation, 1, 1);
validStd = stdCummins > 0 & isfinite(stdCummins) & isfinite(stdApproximation);
stdDifferencePercent = NaN(1,6);
stdDifferencePercent(validStd) = 100 * ...
    (stdApproximation(validStd) ./ stdCummins(validStd) - 1);
stdLabel = repmat({'STD vs. Cummins N/A'}, 1, 6);
stdLabel(validStd) = arrayfun(@(difference) sprintf('STD vs. Cummins %+.1f%%', difference), ...
    stdDifferencePercent(validStd), 'UniformOutput', false);

% Add cruise speed to surge velocity for plotting.
eta_dot(:,1)    = U + eta_dot(:,1);
eta_dot_eq(:,1) = U + eta_dot_eq(:,1);

%% -----  LEFT COLUMN : velocities (DOFs 1,2,6)  -----
for k = 1:3
    DOF = velDOFs(k);
    subplot(3,2,(k-1)*2 + 1);                       % (row k, col 1)

    plot(t, eta_dot(:,DOF),    'b-.', ...
         t, eta_dot_eq(:,DOF), 'r-', 'LineWidth',1.5);

    ylabel('Velocity');
    legend('Cummins equation', ...
           'A_{eq} and B_{eq} approx.');

    title({responseTitles{DOF}, stdLabel{DOF}});

    xlabel('Time (s)');
    grid on;
end

%% -----  RIGHT COLUMN : positions (DOFs 3,4,5)  -----
for k = 1:3
    DOF = posDOFs(k);
    subplot(3,2,k*2);                              % (row k, col 2)

    plot(t, eta_cummins(:,DOF), 'b-.', ...
         t, eta_eq(:,DOF),      'r-', 'LineWidth',1.5);

    ylabel('Amplitude');
    legend('Cummins equation', ...
           'A_{eq} and B_{eq} approx.');

    title({responseTitles{DOF}, stdLabel{DOF}});

    xlabel('Time (s)');
    grid on;
end

% Uniform font sizing
set(findall(responseFigure,'type','text'),   'FontSize',11)
set(findall(responseFigure,'type','legend'), 'FontSize',8)
end
