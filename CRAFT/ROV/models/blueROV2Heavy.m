function [xdot, vesselOut, B] = blueROV2Heavy(x, tau_ext, Vc, betaVc, vD_c, w0_spectrum)
% blueROV2Heavy  Unified 6-DOF seakeeping and maneuvering model for BlueROV2 Heavy.
%
% [xdot, vessel, B] = blueROV2Heavy(x, tau_ext, Vc, betaVc, vD_c, w0_spectrum)
%   x = [u v w p q r north east down phi theta psi]' is the state in
%       forward-starboard-down body axes and NED coordinates (SI units).
%   tau_ext = [X Y Z K M N]' contains the applied forces and moments at CG
%       (N, N m), including control, first-order waves, and mean wave drift.
%   Vc, betaVc, vD_c specify horizontal current speed (m/s), NED azimuth
%       (rad), and positive-down vertical current velocity (m/s).
%   w0_spectrum is the PM frequency parameter (rad/s) used for the
%       power-based reduction. It defaults to 1 rad/s if omitted or empty.
%   B is the 6-by-8 thruster configuration matrix in Skaldebo et al. (2023),
%       Eq. (24), referenced to CG. Columns 1:4 are horizontal thrusters and
%       columns 5:8 are vertical thrusters. The paper's numbering and signed
%       thrust directions are retained, including vertical signs [-1 1 1 -1].
%
% The MSS-Capytaine export uses hydrodynamic_reference = 'CG'.
% The viscous-damping inputs come from the MAT-file. The equivalent matrices
% are cached and recomputed when w0_spectrum changes. Run "clear blueROV2Heavy"
% to reload an updated MAT-file.
%
%   eta_dot = J(eta) * nu
%   M * nu_r_dot + (CRB + CA + D(nu_r)) * nu_r + g(eta) = tau_ext
%
% Weight and buoyancy are computed separately from mass and displaced volume.
% SIMblueROV2Heavy evaluates the wave RAOs and applies the loads through tau_ext.
%
% References:
%   M. Skaldebo, H. B. Amundsen, B. Su, and E. Kelasidi (2023). Modeling of
%   Remotely Operated Vehicle (ROV) Operations for Aquaculture. IEEE ICMA,
%   pp. 705-712. https://doi.org/10.1109/ICMA57826.2023.10215600
%   T. I. Fossen (2025). Maneuvering Coefficient Estimation from Frequency-
%   Dependent Added Mass and Damping: A Power-Based Approach. Ocean
%   Engineering, 341, 122494.
%   T. I. Fossen (2027). Handbook of Marine Craft Hydrodynamics and Motion
%   Control, 3rd ed., John Wiley & Sons Ltd.
%
% Author:    Thor I. Fossen
% Date:      2026-12-03

persistent vessel w0_cached W buoyancy B_thruster r_bG r_bB

% ------------------------------------------------------------------------------
% PERSISTENT INITIALIZATION
% ------------------------------------------------------------------------------
if nargin < 6 || isempty(w0_spectrum)
    w0_spectrum = 1.0;
end
if isempty(vessel)
    matFile = resolveHydroVesselFile('blueROV2Heavy.mat');
    rovData = load(matFile, 'vessel');
    vessel = rovData.vessel;
    r_bG = zeros(3,1);
    r_bB = vessel.main.CB(:) - vessel.main.CG(:);

    W = vessel.main.m * vessel.main.g;
    buoyancy = vessel.main.rho * vessel.main.g * vessel.main.nabla;
    % Skaldebo et al. (2023), Eq. (24), with the published signs and rounding.
    % The paper uses CG as the body origin, matching the MAT-file reference.
    B_thruster = [ ...
         0.707   0.707  -0.707  -0.707   0       0       0       0
        -0.707   0.707  -0.707   0.707   0       0       0       0
         0       0       0       0      -1       1       1      -1
         0.06   -0.06    0.06   -0.06   -0.218  -0.218   0.218   0.218
         0.06   -0.06    0.06   -0.06    0.120  -0.120   0.120  -0.120
        -0.1888  0.1888  0.1888 -0.1888  0       0       0       0];
end
if ~isequal(w0_spectrum, w0_cached)
    vessel = computeManeuveringModel(vessel, w0_spectrum, ...
        vessel.powerBased.T_1236, vessel.powerBased.delta_zeta_45, 0);
    w0_cached = w0_spectrum;
end
vesselOut = vessel;
B = B_thruster;

% ------------------------------------------------------------------------------
% CURRENT AND RELATIVE VELOCITY
% ------------------------------------------------------------------------------
nu = x(1:6);
eta = x(7:12);
nu2 = nu(4:6);

Vtotal = hypot(Vc, vD_c);
gammaVc = atan2(vD_c, Vc);
[nu_c, nu_c_dot] = oceanCurrents(Vtotal, betaVc, gammaVc, eta(4:6), nu2);
nu_r = nu - nu_c;

% ------------------------------------------------------------------------------
% NONLINEAR 6-DOF EQUATIONS OF MOTION
% ------------------------------------------------------------------------------
[~, CRB] = rbody(vessel.main.m, ...
    vessel.main.k44, vessel.main.k55, vessel.main.k66, nu2, r_bG);
CA = m2c(vessel.MA, nu_r);

% Quadratic rotational damping in roll, pitch, and yaw.
D_nonlinear = vessel.D;
kappa = vessel.powerBased.nonlinear_456;
for i = 4:6
    D_nonlinear(i,i) = vessel.D(i,i) * (1 + kappa(i-3) * abs(nu_r(i)));
end

g_eta = gvect(W, buoyancy, eta(5), eta(4), r_bG, r_bB);
nudot = nu_c_dot + vessel.Minv * (tau_ext ...
    - (CRB + CA + D_nonlinear) * nu_r - g_eta);

J = eulerang(eta(4), eta(5), eta(6));
xdot = [nudot; J * nu];

end
