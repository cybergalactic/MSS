function [xdot, tau_cmd, tau_p] = surveyUSV(x, tau_ext, vessel, gyro)
% surveyUSV  Low-speed 6-DOF survey USV with a single-gimbal gyrostabilizer.
%
% The equations of motion are evaluated at CG. Position and linear velocity
% refer to CG, and all moments and model matrices are about CG.
%
%   x          14x1 state [nu; eta; alpha; v_gimbal].
%              nu = [u v w p q r]' in body-fixed FSD axes.
%              eta = [north east down phi theta psi]', with down
%              measured from the hydrostatic equilibrium.
%              alpha is the gimbal angle (rad) and v_gimbal its rate (rad/s).
%   tau_ext    6x1 external force and moment vector.
%   vessel     surveyUSV.mat data processed by computeManeuveringModel.
%   gyro       Parameters and gains configured in SIMsurveyUSV.
%   tau_cmd    Commanded precession torque (N m).
%   tau_p      Applied precession torque (N m).
%
% The hull retains all power-based inertia and damping couplings. The MAT
% file's rigid-body inertia already includes the installed gyro. The gyro
% adds a body roll moment. The model is valid inside the gimbal travel range.

nu = x(1:6);
eta = x(7:12);
alpha = x(13);
v_gimbal = x(14);
c = cos(alpha);
p = nu(4);

% Low-speed hull damping with the catalogue's quadratic multipliers.
rotations = 4:6;
d_quad = diag(vessel.D(rotations, rotations)) ...
    .* vessel.powerBased.nonlinear_456(:);
damping = vessel.D * nu;
damping(rotations) = damping(rotations) ...
    + d_quad .* abs(nu(rotations)) .* nu(rotations);

if gyro.enabled
    tau_ext(4) = tau_ext(4) - gyro.K_g * v_gimbal * c;
end

C = m2c(vessel.M, nu);
nu_dot = vessel.Minv * (tau_ext - C * nu - damping - vessel.G * eta);
eta_dot = eulerang(eta(4), eta(5), eta(6)) * nu;

% A centered, locked gimbal supplies the gyro-off reference.
tau_cmd = 0;
tau_p = 0;
gimbal_dot = zeros(2, 1);

if gyro.enabled

    % Use the roll acceleration after applying the gyroscopic roll moment.
    sigma = (gyro.k / gyro.K_g) * c * p;
    sigma_dot = (gyro.k / gyro.K_g) * (c * nu_dot(4) ...
        - p * v_gimbal * sin(alpha));
    v_d = sigma - gyro.lambda * alpha;
    e_v = v_gimbal - v_d;
    d = gyro.B_g + gyro.D_g * abs(v_gimbal);
    gravity = gyro.G_g * sin(alpha);

    tau_cmd = gyro.I_g * (sigma_dot - gyro.lambda * v_gimbal) ...
        + d * v_d + gravity - gyro.K_v * e_v;
    tau_p = sat(tau_cmd, gyro.tau_max);

    % Karnopp law. With delta = K_coulomb = 0 it reduces to viscous friction.
    T = gyro.K_g * c * p + tau_p - gravity;

    if abs(v_gimbal) < gyro.delta
        friction = sign(T) * min(abs(T), gyro.K_coulomb);
    else
        friction = gyro.K_coulomb * sign(v_gimbal) + d * v_gimbal;
    end

    gimbal_dot = [v_gimbal; (T - friction) / gyro.I_g];
end

xdot = [nu_dot; eta_dot; gimbal_dot];

end
