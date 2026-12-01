function M_RB = eelumeRigidBodyMass(m,l,r,z_g)
% M_RB = eelumeRigidBodyMass(m,l,r,z_g) computes the 6x6 rigid body mass matrix of
% a uniform cylinder with a rod placed at the bottom to put the center of
% gravity in the prescribed place. The function assumes x_g = 0.5*l and
% y_g = 0. Furthermore, this function assumes that the reference frame is
% placed at the end of the cylinder with the x-axis pointing into it.
%
% Author:     Henrik M. Schmidt-Didlaukies
% Date:       2024-08-14
% Revisions:

    m_r = abs(z_g)/r*m;
    m_c = m-m_r;

    I_c = m_c*diag([0.5*r^2, 0.25*r^2 + l^2/3, 0.25*r^2 + l^2/3]);
    I_r = m_r*[z_g^2, 0, -0.5*l*z_g; 0, z_g^2+l^2/3, 0; -0.5*l*z_g, 0 , l^2/3];

    I_R = I_c + I_r;
    r_g  = [0.5*l 0 z_g]';

    M_RB = [m*eye(3), -m*Smtrx(r_g);
            m*Smtrx(r_g), I_R];

end
