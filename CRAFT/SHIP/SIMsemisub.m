function SIMsemisub()
% This script simulates a semisubmersible with two pontoons and four columns.
% rig.m supplies the model matrices at CG for integration. Following
% Fossen (2027), eta, nu, M and the DP wrench refer to the selected CO.
% The suffix _CG identifies quantities referred to CG.
%
% Main characteristics:
%   m = 27 162 500 kg (mass)
%   H_p = 13.0 m (pontoon height)
%   B_p = 12.0 m (pontoon width)
%   L_p = 84.6 m (pontoon length)
%   Design draft = 23.6 m
%
% Author:     Thor I. Fossen
% Date:       2019-03-12
% Revisions:  
%   2020-10-22 : Tuning of the PID controller.
%   2020-08-04 : Major updates.
%   2024-03-27 : DP control law replaced by PIDnonlinearMIMO.m. 
%   2024-04-19 : Enhanced compatibility with GNU Octave.
%   2026-12-04 : Integrate at CG using rig('CG') and use a selectable CO
%                for DP and logging, with the design waterline as default.

clearvars;
close all;
clear PIDnonlinearMIMO;        % Clear persistent integrator state

[M_CG, D_CG, G_CG, ~, ~, ~, r_bB_CG, ~, ~, ~, r_bW_CG] = rig('CG');

% ------------------------------------------------------------------------------
%% USER INPUTS
% ------------------------------------------------------------------------------
% CO_shift points from the selected CO to CG in FSD body axes (m).
% r_bW_CG points from CG to midships on the design waterline.
% Use CO_shift = zeros(3,1) to select CG for DP and logging.
CO_shift = -r_bW_CG;           % Select midships on the design waterline
r_bG = CO_shift;               % Vector from selected CO to CG (m)
r_bB = r_bB_CG + CO_shift;     % Vector from selected CO to CB (m)

T_final = 200;	               % Final simulation time (s)
h = 0.1;                       % Sampling time (s)

% Environmental data
nu_c = [-1.0 -0.2 0 0 0 0]';    % ocean current velocities

% Nonlinear PID controller  
psi_d = deg2rad(10);            % Heading angle step
eta_ref = [0 0 psi_d]';         % DP system setpoints
wn = 0.2;                       % Closed-loop natural frequency (rad/s)
zeta = 1.0;                     % Closed-loop relative damping factor  
T_f = 5;                        % Low-pass filter time constant (s)

% Initial values at CO
eta = [0 0 0 deg2rad(10) deg2rad(5) 0]';   % Generalized position vector
nu  = zeros(6,1);                          % Generalized velocity vector

% Time vector initialization
t = 0:h:T_final;                % Time vector from 0 to T_final          
nTimeSteps = length(t);         % Number of time steps

% nu_CG = H * nu and tau = H' * tau_CG.
H = Hmtrx(r_bG);
Hinv = Hmtrx(-r_bG);
M = H' * M_CG * H;             % System inertia at CO for DP tuning
Minv_CG = invQR(M_CG);

% The CG heave state is measured from upright hydrostatic equilibrium.
r_nG_equilibrium = Rzyx(0, 0, eta(6)) * r_bG;
R = Rzyx(eta(4), eta(5), eta(6));
eta_CG = eta;
eta_CG(1:3) = eta(1:3) + (R * r_bG - r_nG_equilibrium);
nu_CG = H * nu;

% Display simulation options
displayControlMethod();

% ------------------------------------------------------------------------------
%% MAIN LOOP
% ------------------------------------------------------------------------------
simdata = zeros(nTimeSteps, 12); % Pre-allocate matrix for efficiency

for i=1:nTimeSteps

    % Position and velocity at CO for DP and logging
    nu = Hinv * nu_CG;
    eta = eta_CG;
    R = Rzyx(eta(4), eta(5), eta(6));
    eta(1:3) = eta_CG(1:3) + (r_nG_equilibrium - R * r_bG);

    % Apply the position and heading perturbations at CO.
    eta(1) = eta(1) + 0.01 * randn;
    eta(2) = eta(2) + 0.01 * randn;
    eta(6) = eta(6) + 0.0001 * randn;

    % DP control law
    if t(i) > 100
        eta_ref = [0 0 -psi_d]';
    end

    tau_thr = PIDnonlinearMIMO(eta,nu,eta_ref,M,wn,zeta,T_f,h);

    % Store data for presentation
    simdata(i,:) = [eta', nu'];

    % Shift the perturbed position and the DP wrench to CG for integration.
    R = Rzyx(eta(4), eta(5), eta(6));
    eta_CG = eta;
    eta_CG(1:3) = eta(1:3) + (R * r_bG - r_nG_equilibrium);
    tau_thr_CG = Hinv' * tau_thr;
    nudot_CG = Minv_CG * (tau_thr_CG - D_CG * (nu_CG - nu_c) - G_CG * eta_CG);

    % Euler integration at CG (Fossen 2027, Eqs. B27-B28).
    J = eulerang(eta(4), eta(5), eta(6));
    nu_CG = nu_CG + h * nudot_CG;
    eta_CG = eta_CG + h * J * nu_CG;

end

% ------------------------------------------------------------------------------
%% PLOTS
% ------------------------------------------------------------------------------
scrSz = get(0, 'ScreenSize'); % Returns [left bottom width height]
legendLocation = 'best';
if isoctave; legendLocation = 'northeast'; end

x     = simdata(:,1); 
y     = simdata(:,2);          
z     = simdata(:,3);   
phi   = rad2deg(simdata(:,4)); 
theta = rad2deg(simdata(:,5)); 
psi   = rad2deg(simdata(:,6));
u     = simdata(:,7);
v     = simdata(:,8);
w     = simdata(:,9);
p     = rad2deg(simdata(:,10));
q     = rad2deg(simdata(:,11));
r     = rad2deg(simdata(:,12)); 

figure(1); 
if ~isoctave; set(gcf,'Position',[1, 1, scrSz(3)/3, scrSz(4)]); end
subplot(211)
plot(y,x)
axis('equal')
grid
xlabel('East')
ylabel('North')
title('Semisub xy-plot (m)')
subplot(212)
plot(t,x,t,y),title('Semisub positions (m)'),
legend('x position','y position','Location',legendLocation)
grid
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)
set(findall(gcf,'type','legend','Location',legendLocation),'FontSize',14)

figure(2); figure(gcf)
subplot(311)
plot(t,phi),xlabel('time (s)')
title('Roll angle \phi (deg)')
grid
subplot(312)
plot(t,theta),xlabel('time (s)')
title('Pitch angle \theta (deg)')
grid
subplot(313)
plot(t,psi)
hold on
plot( [0, t(end)],-rad2deg([psi_d, psi_d]),'c')
plot( [0, t(end)], rad2deg([psi_d, psi_d]),'c')
hold off
xlabel('time (s)')
title('Yaw angle \psi (deg)')
grid
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)
set(findall(gcf,'type','legend','Location',legendLocation),'FontSize',14)

% Display the vessel data and an image of the vessel
vesselData = {...
    'Pontion length', '84.6 m', ...
    'Pontoon width', '12.0 m', ...
    'Pontoon height', '13.0 m', ...
    'Width of box-shaped leg', '16.0 m', ...  
    'Mass', '27 000 tonnes'};
displayVehicleData('Semisubmersible: 2 Pontoons and 4 Legs', ...
    vesselData, 'semisub.jpg', 3);

end

%% DISPLAY CONTROL METHOD
function displayControlMethod()
    disp('--------------------------------------------------------------------');
    disp('MSS toolbox: Semisubmersible');
    disp('Two pontoons and four legs rig')
    disp('DP system: MIMO nonlinear PID controller');
    disp('--------------------------------------------------------------------');
    disp('Simulating...');
end
