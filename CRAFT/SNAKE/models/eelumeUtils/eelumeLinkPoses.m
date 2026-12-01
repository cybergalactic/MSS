function [pos, rot] = eelumeLinkPoses(pos_b,quat_b,theta,kc)
% [pos, rot] = eelumeLinkPoses(pos_b,quat_b,theta,kc) returns the NED link
% origins as columns of pos and the link-to-NED rotations as cells of rot.
% The model structure kc is returned by eelume().
%
% Author: Henrik M. Schmidt-Didlaukies
% Date:   2024-08-14

[~, ~, order, parent, joint, offset, rotation] = eelumeJointKinematics(theta,kc);
pos = zeros(3,kc.n_links);
rot = cell(kc.n_links,1);
pos(:,kc.base) = pos_b;
rot{kc.base} = Rquat(quat_b);
for i = order
    j = joint(i);
    p = parent(i);
    pos(:,i) = pos(:,p) + rot{p}*offset(:,j);
    rot{i} = rot{p}*rotation{j};
end
end
