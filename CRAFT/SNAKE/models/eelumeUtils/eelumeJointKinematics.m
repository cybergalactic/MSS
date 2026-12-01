function [H, phi, order, parent, joint, offset, rotation] = eelumeJointKinematics(theta,kc)
% Compute parent-to-child motion transforms for both branches of the robot.
% Order lists the links from the base outwards. H and phi are indexed by
% joint. H maps a parent's twist to the child's frame and H' maps the
% child's wrench to the parent. phi maps the joint rate to a child twist.

order = [kc.base+1:kc.n_links, kc.base-1:-1:1];
parent = [2:kc.base, 0, kc.base:kc.n_links-1];
joint = [1:kc.base-1, 0, kc.base:kc.n_joints];
H = cell(kc.n_joints,1);
phi = kc.jointAxis;
offset = zeros(3,kc.n_joints);
rotation = cell(kc.n_joints,1);

for j = 1:kc.n_joints
    R = kc.jointRotation{j}(theta(j));
    p = [kc.l(j); 0; 0];
    if j < kc.base
        R = R';
        p = -R*p;
    end
    offset(:,j) = p;
    rotation{j} = R;
    H_offset = Hmtrx(p);
    H{j} = [R', R'*H_offset(1:3,4:6); zeros(3), R'];
    if j < kc.base
        phi(:,j) = -H{j}*phi(:,j);
    end
end
end
