function B = eelumeThrusterMatrix(theta,kc)
% B = eelumeThrusterMatrix(theta,kc) maps the thruster forces to a base
% wrench followed by the joint torques. The model structure kc is
% returned by eelume().
%
% Author: Henrik M. Schmidt-Didlaukies
% Date:   2024-08-14
%
% Reference:
% H. M. Schmidt-Didlaukies, A. J. Sorensen, K. Y. Pettersen (2018).
% Modeling of Articulated Underwater Robots for Simulation and Control.
% IEEE/OES Autonomous Underwater Vehicle Workshop.

[H, phi, ~, parent, joint] = eelumeJointKinematics(theta,kc);
B = zeros(6 + kc.n_joints,kc.n_thrusters);
for k = 1:kc.n_thrusters
    i = kc.thruster_parent(k);
    wrench = kc.b(:,k);
    while i ~= kc.base
        j = joint(i);
        B(6+j,k) = phi(:,j)'*wrench;
        wrench = H{j}'*wrench;
        i = parent(i);
    end
    B(1:6,k) = wrench;
end
end
