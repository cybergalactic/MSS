function exLoadCondition(vessel)
% exLoadCondition plots heave, roll, and pitch periods versus loading parameters.
% Roll and pitch periods are plotted against GM_T and GM_L, respectively;
% the heave period is plotted against draft T. The undamped, decoupled
% estimates use the center of flotation (CF), as in Chapter 4.
%
% Example calls:
%   exLoadCondition          % Use the bundled supply vessel
%   exLoadCondition(vessel)  % Use an MSS surface-vessel structure
%
% Author:    Thor I. Fossen
% Date:      2005-09-26
% Revisions:
%   2019-04-25: Extended to include heave, roll, and pitch.
%   2026-10-27: Use vesselPeriods; move loadcond to exLoadCondition.
%   2026-10-27: Load the default supply MAT-file from the MATLAB path.
%   2026-12-21: Use undamped natural frequencies and refer coefficients to CF.

if nargin < 1
    data = load(resolveHydroVesselFile('supply.mat'),'vessel');
    vessel = data.vessel;
end

% Shift the first speed case from its data reference to CF.
T = vessel.main.T;
g = vessel.main.g;
G = vessel.C(:,:,end,1);
if strcmp(hydrodynamicReference(vessel), 'CG')
    r_CF_ref = vessel.main.CG(:) - vessel.main.CF(:);
else
    % For the WAMIT waterline origin, recover CF from heave coupling.
    r_CF_ref = [G(3,5); -G(3,4); 0] / G(3,3);
end
H = Hmtrx(r_CF_ref);
MRB = H' * vessel.MRB * H;
G = H' * G * H;
A = vessel.A(:,:,:,1);
B = vessel.B(:,:,:,1);
for k = 1:numel(vessel.freqs)
    A(:,:,k) = H' * A(:,:,k) * H;
    B(:,:,k) = H' * B(:,:,k) * H;
end

[~,~,~,omega_n] = vesselPeriods(vessel.freqs,MRB,A,B,G,'decoupled',false);
periods = 2*pi ./ omega_n;
T3 = periods(1); T4 = periods(2); T5 = periods(3);
M44 = G(4,4) / omega_n(2)^2;
M55 = G(5,5) / omega_n(3)^2;
kappa_roll  = M44 / MRB(4,4) - 1;
kappa_pitch = M55 / MRB(5,5) - 1;
W = vessel.main.rho * g * vessel.main.nabla;
GM_T = G(4,4) / W;
GM_L = G(5,5) / W;

T_draft = 0.01:0.1:1.5*T;
T_heave = 2*pi*sqrt(2*T_draft/g);
GMT = linspace(min(1,GM_T/2),1.2*GM_T,100);
T_roll  = 2*pi*sqrt(M44./(W*GMT));
GML = linspace(min(10,GM_L/2),1.2*GM_L,100);
T_pitch  = 2*pi*sqrt(M55./(W*GML));

% Plots
figure(100)
subplot(311)
plot(T_draft,T_heave,'-','linewidth',2)
hold on
plot(T,T3,'r*','MarkerSize',7,'linewidth',2)
plot([0 max(T_draft)],[T3 T3],'k-')
hold off
legend('T_{heave} = 2\pi\surd(2T/g)',...
    sprintf('Design: T = %3.2f m, T = %3.2f s',T,T3))
xlabel('T (m)')
ylabel('T_3 (s)')
title('Heave period T_3 (s) as a function of T (m)')

subplot(312)
plot(GMT,T_roll,'-','linewidth',2)
hold on
plot(GM_T,T4,'r*','MarkerSize',7,'linewidth',2)
plot([0 max(GMT)],[T4 T4],'k-')
hold off
legend(sprintf('k_{roll} = %3.2f',kappa_roll),...
    sprintf('Design: GM_T = %3.2f m, T_4 = %3.2f s',GM_T,T4))
xlabel('GM_T (m)')
ylabel('T_4 (s)')
title('Roll period T_4 (s) as a function of GM_T (m)')

subplot(313)
plot(GML,T_pitch,'-','linewidth',2)
hold on
plot(GM_L,T5,'r*','MarkerSize',7,'linewidth',2)
plot([0 max(GML)],[T5 T5],'k-')
hold off
legend(sprintf('k_{pitch} = %3.2f',kappa_pitch),...
    sprintf('Design: GM_L = %3.2f m, T_5 = %3.2f s',GM_L,T5))
xlabel('GM_L (m)')
ylabel('T_5 (s)')
title('Pitch period T_5 (s) as a function of GM_L (m)')

end
