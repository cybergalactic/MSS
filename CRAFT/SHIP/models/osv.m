function [xdot, U, M, thrusters, vessel] = osv(x, ui, Vc, betaVc, omega_powerBased)
% osv evaluates the nonlinear 6-DOF model of the 82.8 m offshore supply vessel
% in supply.mat.
% The body-fixed origin (CO) is midships on the design waterline. The state,
% speed, returned mass matrix, and thruster lever arms refer to CO.
%
% The hull equations are evaluated at CG, the reference of the Capytaine
% data. computeManeuveringModel forms the equivalent added mass MA = A_eq
% and total linear damping D = B_eq + Bv using the selected power-based frequency
% parameter and the damping inputs stored in supply.mat.
%
% Inputs:
%   x       [u v w p q r north east down phi theta psi]' at CO.
%           Down is measured from the upright hydrostatic equilibrium.
%   ui      [n1 n2 n3 n4 alpha1 alpha2]' for two bow tunnel thrusters and
%           two stern azimuth thrusters (RPM and rad).
%   Vc      Optional horizontal ocean-current speed in NED (m/s).
%   betaVc  Optional NED azimuth towards which the current flows (rad).
%   omega_powerBased  Optional power-based weighting parameter (rad/s, default 1).
%
% Outputs:
%   xdot       State derivative at CO.
%   U          Horizontal speed at CO (m/s).
%   M          6x6 system inertia matrix about CO.
%   thrusters  Thrust limits, rated speeds, and horizontal lever arms.
%   vessel     Hydrodynamic model and RAO data at CG.
%
% Call osv() to display vessel data or [~,~,M,thrusters] = osv() to get
% the inertia and actuator data for DP control and allocation. Use
% osv([], [], [], [], omega_powerBased) to query the model at a specified frequency.
%
% Reference:
%   Fossen, T. I. (2027). Handbook of Marine Craft Hydrodynamics and Motion
%   Control, 3rd ed., John Wiley & Sons Ltd., Chichester, UK.
%
% Author:    Thor I. Fossen
% Date:      2024-03-25
% Revisions:
%   2024-04-22: Enhanced compatibility with GNU Octave.
%   2024-06-07: Added M as an optional output argument.
%   2026-11-02: Use oceanCurrents with the full attitude and evaluate the
%               added-mass Coriolis matrix at the relative velocity.
%   2026-12-04: Use supply.mat and power-based hydrodynamics. Evaluate the
%               hull equations at CG and reference the state to the waterline.
%               Rate each bow tunnel thruster at 400 kN.

persistent model H Hinv massMatrix r_bG actuator K_thr

if nargin < 5 || isempty(omega_powerBased)
    omega_powerBased = 1.0;
end

if isempty(model) || ~isequal(model.powerBased.omega_p, omega_powerBased)
    data = load(resolveHydroVesselFile('supply.mat'), 'vessel');
    vessel = computeManeuveringModel(data.vessel, omega_powerBased);

    % The geometry origin is midships on the design waterline.
    % H maps velocities from CO to CG, and Hinv' maps wrenches to CG.
    r_bG = vessel.main.CG(:);
    H = Hmtrx(r_bG);
    Hinv = Hmtrx(-r_bG);
    massMatrix = H' * vessel.M * H;

    % Thrust is K_max * abs(n/n_max) * (n/n_max) for each thruster.
    actuator.K_max = [400e3; 400e3; 420e3; 655e3];   % N
    actuator.n_max = [140; 140; 150; 200];           % RPM
    actuator.l_x = [37, 35, -vessel.main.Lpp/2, -vessel.main.Lpp/2];
    actuator.l_y = [0, 0, 7, -7];
    K_thr = diag(actuator.K_max ./ actuator.n_max.^2);
    model = vessel;
end

vessel = model;
M = massMatrix;
thrusters = actuator;

if nargin == 0 || isempty(x)
    xdot = zeros(12,1);
    U = 0;
    if nargout == 0
        displayOSV(vessel, M, H, r_bG);
    end
    return
end

if nargin < 3, Vc = 0; end
if nargin < 4, betaVc = 0; end

% Transform body velocity and hydrostatic heave to CG.
nu = x(1:6);
eta = x(7:12);
nu_CG = H * nu;
eta_CG = eta;
[J, R] = eulerang(eta(4), eta(5), eta(6));
r_nG = R * r_bG;
eta_CG(3) = eta(3) + r_nG(3) - r_bG(3);
U = norm(nu(1:2));

% A spatially uniform current has the same BODY components at CG and CO.
omega = nu(4:6);
[nu_c, nu_c_dot] = oceanCurrents(Vc, betaVc, 0, eta(4:6), omega, 'constant');
nu_r = nu - nu_c;
nu_r_CG = nu_CG - nu_c;

% Use the full rigid-body inertia at CG and the linear-velocity-independent
% representation of the rigid-body Coriolis matrix.
CRB_CG = blkdiag(vessel.main.m * Smtrx(omega), ...
    -Smtrx(vessel.MRB(4:6,4:6) * omega));
CA_CG = m2c(vessel.MA, nu_r_CG);

% Fossen (2027) surge resistance blends the linear term with ITTC quadratic
% drag as the relative surge speed increases.
hull = vessel.main;
u_r_CG = nu_r_CG(1);
Xuu = XuuITTC(u_r_CG, hull.rho, hull.Lpp, hull.B, hull.T, hull.C_B);
D_nonlinear_CG = vessel.D;
D_nonlinear_CG(1,1) = vessel.D(1,1) * exp(-3 * abs(u_r_CG)) - Xuu * abs(u_r_CG);
kappa = vessel.powerBased.nonlinear_456;
for i = 4:6
    D_nonlinear_CG(i,i) = vessel.D(i,i) * (1 + kappa(i-3) * abs(nu_r_CG(i)));
end

% Cross-flow strips and the horizontal thruster configuration are defined
% about midships at CO. Shift both wrenches to CG for the force balance.
tau_crossflow = crossFlowDrag(hull.Lpp, hull.B, hull.T, nu_r);
T_thr = thrConfig({'T', 'T', ui(5), ui(6)}, actuator.l_x, actuator.l_y);
n = ui(1:4);
tau_3dof = T_thr * K_thr * (abs(n) .* n);
tau_thr = [tau_3dof(1); tau_3dof(2); 0; 0; 0; tau_3dof(3)];
tau_CG = Hinv' * (tau_thr + tau_crossflow);

nu_dot_CG = nu_c_dot + vessel.Minv * (tau_CG ...
    - (CRB_CG + CA_CG + D_nonlinear_CG) * nu_r_CG - vessel.G * eta_CG);
eta_dot = J * nu;
xdot = [Hinv * nu_dot_CG; eta_dot];

end


% ------------------------------------------------------------------------------
%% FUNCTIONS
% ------------------------------------------------------------------------------
function displayOSV(vessel, M, H, r_bG)

hull = vessel.main;
r_bB = hull.CB(:) - hull.CG(:) + r_bG;
D = H' * vessel.D * H;
G = H' * vessel.G * H;

fprintf('\nOFFSHORE SUPPLY VESSEL MAIN CHARACTERISTICS\n');
fprintf('Hydrodynamic data: supply.mat (MSS-Capytaine)\n');
fprintf('Coordinate origin (CO): midships on the design waterline\n');
fprintf('Length between perpendiculars: %.2f m\n', hull.Lpp);
fprintf('Beam: %.2f m\n', hull.B);
fprintf('Draft: %.2f m\n', hull.T);
fprintf('Mass: %.0f kg\n', hull.m);
fprintf('Water density: %.0f kg/m^3\n', hull.rho);
fprintf('Volume displacement: %.2f m^3\n', hull.nabla);
fprintf('Block coefficient: %.4f\n', hull.C_B);
fprintf('CO to CG: [% .3f % .3f % .3f] m\n', r_bG);
fprintf('CO to CB: [% .3f % .3f % .3f] m\n', r_bB);
fprintf('Metacentric heights GM_T, GM_L: %.2f, %.2f m\n', hull.GM_T, hull.GM_L);
fprintf('Power-based frequency parameter: %.2f rad/s\n\n', vessel.powerBased.omega_p);
disp('Mass matrix at CO, M = MRB + MA:');
disp(M);
disp('Linear damping matrix at CO, D = B_eq + Bv:');
disp(D);
disp('Hydrostatic restoring matrix at CO, G:');
disp(G);
modalFromMDG(M, D, G, 1);

end
