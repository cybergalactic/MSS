function [xdot, uApplied] = eelume(x,u,kc,Vc,betaVc,vD_c)
% kc = eelume() builds the nine-link Eelume underwater robot model.
%
% [xdot, uApplied] = eelume(x,u,kc,Vc,betaVc,vD_c) evaluates the articulated
% body dynamics and returns the applied actuator inputs after saturation.
% The optional current arguments default to zero. Vc is horizontal speed
% (m/s), betaVc is NED azimuth (rad), and vD_c is positive-down speed (m/s).
%
% The state is x = [nu_b; theta_dot; pos_b; quat_b; theta], where nu_b
% contains the six BODY velocities of the base (m/s and rad/s), pos_b is
% its NED position (m), and quat_b is its scalar-first unit quaternion.
% theta and theta_dot contain the eight joint angles (rad) and rates
% (rad/s). The input u contains eight joint torques (N m) followed by
% twelve thruster forces (N).
%
% Author: Henrik M. Schmidt-Didlaukies
% Date:   2024-06-19
% Revisions:
%   2026-12-01: Integrated the simulation model with the MSS Toolbox.
%
% References:
% S. McMillan, D. E. Orin, R. B. McGhee (1995). Efficient Dynamic
%    Simulation of an Underwater Vehicle with a Robotic Manipulator.
%    IEEE Transactions on Systems, Man, and Cybernetics, vol. 25, no. 8.
% R. Featherstone (2008). Rigid Body Dynamics Algorithms. Springer.
% T. I. Fossen (2027). Handbook of Marine Craft Hydrodynamics and
%    Motion Control. 3rd ed., Wiley.
%
% See also SIMeelume, eelumeThrusterMatrix, eelumeLinkPoses.

nargoutchk(0,2);
if nargin == 0
    xdot = eelumeBuild();
    return
end

narginchk(3,6);
if nargin < 4
    Vc = 0;
end
if nargin < 5
    betaVc = 0;
end
if nargin < 6
    vD_c = 0;
end

x = x(:);
uApplied = sat(u(:), [kc.joint_input_max; kc.thrust_max]);
jointTorque = uApplied(1:kc.n_joints);
thrust = uApplied(kc.n_joints+1:end);
q_b = x(kc.index.quaternion);
theta = x(kc.index.jointAngle);
theta_dot = x(kc.index.jointRate);
nu_b = x(1:6);

rot_b = Rquat(q_b);
[nu_c, nu_c_dot] = oceanCurrents(hypot(Vc,vD_c), betaVc, ...
    atan2(vD_c,Vc), q_b, nu_b(4:6));
[H, phi, order, parent, joint] = eelumeJointKinematics(theta,kc);

nu = zeros(6,kc.n_links);
current = zeros(3,kc.n_links);
down = zeros(3,kc.n_links);
c = zeros(6,kc.n_joints);
b_art = zeros(6,kc.n_links);
M_art = kc.M;
U = zeros(6,kc.n_joints);
V = zeros(kc.n_joints,1);
u_art = zeros(kc.n_joints,1);

% Forward pass: propagate link velocities, currents and gravity direction.
nu(:,kc.base) = nu_b;
current(:,kc.base) = nu_c(1:3);
down(:,kc.base) = rot_b(3,:)';
b_art(:,kc.base) = linkBias(kc, kc.base, nu_b-nu_c, nu_c_dot, down(:,kc.base));

for i = order
    j = joint(i);
    p = parent(i);
    R_child_parent = H{j}(1:3,1:3);
    down(:,i) = R_child_parent*down(:,p);
    current(:,i) = R_child_parent*current(:,p);
    jointVelocity = phi(:,j)*theta_dot(j);
    nu(:,i) = H{j}*nu(:,p) + jointVelocity;
    angularSkew = Smtrx(nu(4:6,i));

    % Spatial motion cross product of the link and joint velocities.
    c(:,j) = [angularSkew*jointVelocity(1:3) + ...
              Smtrx(nu(1:3,i))*jointVelocity(4:6);
              angularSkew*jointVelocity(4:6)];
    nu_r = nu(:,i) - [current(:,i); zeros(3,1)];
    nu_c_dot = [-angularSkew*current(:,i); zeros(3,1)];
    b_art(:,i) = linkBias(kc, i, nu_r, nu_c_dot, down(:,i));
end

for k = 1:kc.n_thrusters
    i = kc.thruster_parent(k);
    b_art(:,i) = b_art(:,i) - kc.b(:,k)*thrust(k);
end

% Backward pass: transmit articulated inertias and biases to the base.
for i = fliplr(order)
    j = joint(i);
    p = parent(i);
    U(:,j) = M_art{i}*phi(:,j);
    V(j) = phi(:,j)'*U(:,j);
    u_art(j) = jointTorque(j) - phi(:,j)'*b_art(:,i);
    M_reduced = M_art{i} - U(:,j)*U(:,j)'/V(j);
    b_reduced = b_art(:,i) + M_reduced*c(:,j) + U(:,j)*u_art(j)/V(j);
    M_art{p} = M_art{p} + H{j}'*M_reduced*H{j};
    b_art(:,p) = b_art(:,p) + H{j}'*b_reduced;
end

% Forward pass: solve for base and joint accelerations.
alpha = zeros(6,kc.n_links);
theta_ddot = zeros(kc.n_joints,1);
alpha(:,kc.base) = -(M_art{kc.base} \ b_art(:,kc.base));
for i = order
    j = joint(i);
    alpha_parent = H{j}*alpha(:,parent(i)) + c(:,j);
    theta_ddot(j) = (u_art(j) - U(:,j)'*alpha_parent)/V(j);
    alpha(:,i) = alpha_parent + phi(:,j)*theta_ddot(j);
end

pos_dot = rot_b*nu_b(1:3);
quat_dot = Tquat(q_b)*nu_b(4:6);
xdot = [alpha(:,kc.base); theta_ddot; pos_dot; quat_dot; theta_dot];
end

function bias = linkBias(kc,i,nu_r,nu_c_dot,down)
M = kc.M{i};
bias = m2c(M,nu_r)*nu_r - M*nu_c_dot - kc.d{i}(nu_r) - kc.G{i}*down;
end
