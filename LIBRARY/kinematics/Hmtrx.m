function H = Hmtrx(r)
% H = HMTRX(r) computes the 6x6 system transformation matrix
% 
% S = Smtrx(r);
% H = [eye(3)     S'
%      zeros(3,3) eye(3) ];       Property: inv(H(r)) = H(-r)
%
% For r pointing from CO to a body-fixed point P, nu_P = H * nu_CO,
% tau_CO = H' * tau_P, and M_CO = H' * M_P * H.
% The NED position shifts as p_P = p_CO + Rzyx(phi,theta,psi) * r(:).
%
% Author:    Thor I. Fossen
% Date:      2001-06-14
% Revisions: 

S = Smtrx(r);
H = [eye(3)     S'
     zeros(3,3) eye(3) ];
