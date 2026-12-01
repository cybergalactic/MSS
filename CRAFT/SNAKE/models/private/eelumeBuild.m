function kc = eelumeBuild()
% Build the nine-link Eelume model. The origin of each link frame is
% at the start of the link and the positive x-axis points along the link.
%
% Author: Henrik M. Schmidt-Didlaukies
% Date:   2024-06-19

g = gravity(63.446827);     % Trondheim, Norway (m/s^2)
rho = 1026;                % Water density (kg/m^3)

%% Link parameters
kc.base = 5;               % Link used as the floating base
link_radius = 0.1 * ones(1,9);
link_length = [0.8395 0.084 1.2760 0.084 1.618 0.084 1.2760 0.084 0.6045];
z_g = [0.01 0 0.01 0 0.01 0 0.01 0 0.01];
mass_ratio = 0.99;         % Vehicle mass / displaced water mass

% Added-mass coefficients for surge, roll and cross-flow
C_a1 = 0.2 * ones(1,9);
C_a4 = [0.1 0 0.5 0 0.5 0 0.5 0 0.1];
C_ac = ones(1,9);

% Drag coefficients for surge, roll and cross-flow
C_d1 = [1 1 1.5 1 1.5 1 1.5 1 1];
C_d4 = [0.1 0.1 0.2 0.1 0.4 0.1 0.2 0.1 0.1];
C_dc = 0.3 * ones(1,9);

%% Joint parameters
jointAxis = 'zyzyzyzy';    % Revolute joint axes from first to last link
kc.joint_input_max = 18 * ones(numel(jointAxis),1);  % N m

%% Thruster parameters
kc.thruster_parent = [3 3 3 3 5 5 5 5 7 7 7 7];
thruster_position = [
    0.3645 -0.174  0
    0.3645  0.174  0
    0.4745  0      0.09
    0.4745  0     -0.09
    0.8665 -0.174  0
    0.8665  0.174  0
    0.7565  0      0.09
    0.7565  0     -0.09
    0.9115 -0.174  0
    0.9115  0.174  0
    0.8015  0     -0.09
    0.8015  0      0.09]';
thrust_direction = [
    1  0 -1
    1  0  1
    0  1  0
    0 -1  0
    1  0  0
    1  0  0
    0  1  0
    0 -1  0
    1  0  1
    1  0 -1
    0  1  0
    0 -1  0]';
kc.n_thrusters = numel(kc.thruster_parent);
kc.thrust_max = 50 * ones(kc.n_thrusters,1);  % N

%% Link inertia, drag and hydrostatic loads
kc.n_links = numel(link_length);
kc.n_joints = kc.n_links - 1;
kc.l = link_length;
kc.M = cell(kc.n_links,1);
kc.d = cell(kc.n_links,1);
kc.G = cell(kc.n_links,1);
for i = 1:kc.n_links
    l = link_length(i);
    r = link_radius(i);
    displacedMass = rho*pi*r^2*l;
    m = mass_ratio * displacedMass;
    r_g = [0.5*l; 0; z_g(i)];
    r_b = [0.5*l; 0; 0];

    kc.M{i} = eelumeRigidBodyMass(m,l,r,z_g(i)) + ...
        eelumeAddedMass(rho,l,r,C_a1(i),C_a4(i),C_ac(i));
    kc.d{i} = @(nu) eelumeDrag(nu,rho,l,r,C_d1(i),C_d4(i),C_dc(i));
    kc.G{i} = g * [(m - displacedMass)*eye(3); ...
        m*Smtrx(r_g) - displacedMass*Smtrx(r_b)];
end

kc.jointRotation = cell(kc.n_joints,1);
kc.jointAxis = zeros(6,kc.n_joints);
for j = 1:kc.n_joints
    if jointAxis(j) == 'z'
        kc.jointAxis(6,j) = 1;
        kc.jointRotation{j} = @(angle) Rzyx(0,0,angle);
    else
        kc.jointAxis(5,j) = 1;
        kc.jointRotation{j} = @(angle) Rzyx(0,angle,0);
    end
end

kc.b = zeros(6,kc.n_thrusters);
for k = 1:kc.n_thrusters
    direction = thrust_direction(:,k) / norm(thrust_direction(:,k));
    kc.b(:,k) = [direction; Smtrx(thruster_position(:,k))*direction];
end

% State layout shared by the model and simulation
kc.index.jointRate = 6 + (1:kc.n_joints);
kc.index.position = 6 + kc.n_joints + (1:3);
kc.index.quaternion = 9 + kc.n_joints + (1:4);
kc.index.jointAngle = 13 + kc.n_joints + (1:kc.n_joints);
end
