function SIMnorthernClipper()
% SIMnorthernClipper simulates nonlinear PID dynamic positioning with
% the 76.2 m Northern Clipper low-speed model and example thruster
% parameters.
%
% Dependencies:  
%   northernClipper.m   - Northern Clipper low-speed dynamics.
%   PIDnonlinearMIMO.m   - Implements the MIMO nonlinear PID controller.
%
% Author:     Thor I. Fossen
% Date:       2026-08-12
% Revisions:

clear PIDnonlinearMIMO          % Clear the persistent PID variables
clearvars;
close all;

% Define simulation parameters
T_final = 500;	                % Final simulation time (s)
h = 0.1;                        % Sampling time (s)

% Environment
Vc = 0.5;                       % Ocean current speed (m/s)
betaVc = deg2rad(20);           % Ocean current direction (rad)

% DP control law
psi_ref = deg2rad(50);
eta_ref = [ 5 5 psi_ref ]';     % DP setpoint
wn = diag([0.1, 0.1, 0.2]);     % Closed-loop natural frequencies
zeta = diag([1, 1, 1]);         % Closed-loop relative damping ratios
T_f = 10;                       % Setpoint LP-filter time constant
[~,~,M] = northernClipper();    % Mass matrix for gain initialization

% Example thrust coefficients and configuration (Fossen 2027, Ch. 11.2)
%   #1 Bow tunnel thruster (RPM)
%   #2 Bow tunnel thruster (RPM)
%   #3 Stern tunnel thruster (RPM)
%   #4 Stern tunnel thruster (RPM)
%   #5 Right main propeller (RPM)
%   #6 Left main propeller (RPM)
L    =  76.2;                           % Length of ship (m)
T_n = 1;                                % Propeller speed time constant (s)

% Thrust_max(i) = K(i) * n_max(i)^2
n_max = [250, 250, 250, 250, 160, 160]'; % RPM saturation limits

% Tunnel thruster: 3.2 * 250^2 = 200 kN
% Main propeller: 31.2 * 160^2 = 799 kN
K_thr = diag([3.2, 3.2, 3.2, 3.2, 31.2, 31.2]);

T_thr = thrConfig( {'T','T','T','T','M','M'}, ...
    [30, 22, -22, -30, -L/2, -L/2], [0, 0, 0, 0, 8, -8] );

W = diag([1 1 1 1 1 1]);    % Control allocation propeller weights

% Initial states
eta = zeros(3,1);     % eta = [ x y psi ]'
nu = zeros(3,1);      % nu  = [ u v r ]'
n = zeros(6,1);       % Vector of propeller speed states

% Time vector initialization
t = 0:h:T_final;                % Time vector from 0 to T_final          
nTimeSteps = length(t);         % Number of time steps

% Display simulation options
displayControlMethod();

%% MAIN LOOP
simdata = zeros(nTimeSteps, 18); % Pre-allocate matrix for efficiency

for i=1:nTimeSteps

    % Measurements
    eta(1) = eta(1) + 0.01 * randn;
    eta(2) = eta(2) + 0.01 * randn;
    eta(3) = eta(3) + 0.0001 * randn;

    % Current velocities
    u_c = Vc * cos(betaVc - eta(3));    % current surge velocity
    v_c = Vc * sin(betaVc - eta(3));    % current sway velocity
    nu_r = nu - [u_c, v_c, 0]';         % relative velocity vector

    % DP control system
    tau_PID = PIDnonlinearMIMO(eta,nu,eta_ref,M,wn,zeta,T_f,h);

    % Control allocation using the weight matrix W
    u_alloc = allocPseudoinverse(K_thr,T_thr,W,tau_PID);
    n_c = sign(u_alloc) .* sqrt(abs(u_alloc));

    % Propeller saturation
    for j = 1:6                     % RPM saturation
        if abs(n(j)) > n_max(j)
            n(j) = sign(n(j)) * n_max(j);
        end
    end

    % Ship and propeller dynamics 
    u_thr = abs(n) .* n;
    tau = T_thr * K_thr * u_thr;
    xdot = northernClipper([eta; nu_r], tau);
    ndot = (n_c - n) / T_n;

    % Store data for presentation
    simdata(i,:) = [nu',eta',n',n_c'];

    % Euler's integration methods (k+1), (Fossen 2027, Appendix B)
    nu = nu + h * xdot(4:6);                % Forward Euler
    eta = eta + h * Rzyx(0,0,eta(3)) * nu;  % Backward Euler
    n = n + h * ndot;
    n = min(max(n,-n_max),n_max);

end

%% PLOTS
scrSz = get(0, 'ScreenSize'); % Returns [left bottom width height]

u     = simdata(:,1); 
v     = simdata(:,2);          
r     = rad2deg(simdata(:,3));   
x     = simdata(:,4);
y     = simdata(:,5);
psi   = rad2deg(simdata(:,6));
n     = simdata(:,7:12);
n_c   = simdata(:,13:18);

figure(1); 
set(gcf,'Position',[1, 1, scrSz(3)/3, scrSz(4)]);
plot(y,x)
title('North-East plot (m)')
xlabel('E'); ylabel('N'); grid
axis equal;
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)
set(findall(gcf,'type','legend'),'FontSize',14)

figure(2)
set(gcf,'Position',[scrSz(3)/3, 1, scrSz(3)/4, scrSz(4)/2]);
subplot(211)
plot(t,r)
xlabel('time (s)')
title('yaw rate r (deg/s)'); grid
subplot(212)
plot(t,psi,[0,t(end)],rad2deg([psi_ref psi_ref]))
xlabel('time (s)')
title('yaw angle \psi (deg)'); grid
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)
set(findall(gcf,'type','legend'),'FontSize',14)

figure(3)
set(gcf,'Position',[scrSz(3)/2, 1, scrSz(3)/2, scrSz(4)/2]);
subplot(321)
plot(t,n_c(:,1),'r',t,n(:,1),'b',[0 t(end)],...
    [n_max(1) n_max(1)],'k',[0 t(end)],-[n_max(1) n_max(1)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Bow tunnel thruster n_1 (RPM)'); grid
subplot(322)
plot(t,n_c(:,2),'r',t,n(:,2),'b',[0 t(end)],...
    [n_max(2) n_max(2)],'k',[0 t(end)],-[n_max(2) n_max(2)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Bow tunnel thruster n_2 (RPM)'); grid
subplot(323)
plot(t,n_c(:,3),'r',t,n(:,3),'b',[0 t(end)],...
    [n_max(3) n_max(3)],'k',[0 t(end)],-[n_max(3) n_max(3)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Stern tunnel thruster n_3 (RPM)'); grid
subplot(324)
plot(t,n_c(:,4),'r',t,n(:,4),'b',[0 t(end)],...
    [n_max(4) n_max(4)],'k',[0 t(end)],-[n_max(4) n_max(4)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Stern tunnel thruster n_4 (RPM)'); grid
subplot(325)
plot(t,n_c(:,5),'r',t,n(:,5),'b',[0 t(end)],...
    [n_max(5) n_max(5)],'k',[0 t(end)],-[n_max(5) n_max(5)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Main propeller n_5 (RPM)'); grid
subplot(326)
plot(t,n_c(:,6),'r',t,n(:,6),'b',[0 t(end)],...
    [n_max(6) n_max(6)],'k',[0 t(end)],-[n_max(6) n_max(6)],'k')
xlabel('time (s)')
legend('Commanded','Actual','Maximum', 'Location', 'northeast')
title('Main propeller n_6 (RPM)'); grid
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)

% Display the vessel data and an image of the vessel
vesselData = {...
    'Length', '76.2 m', ...
    'Mass', '6000 tonnes', ...
    'Low speed model', '< 3.0 m/s'};
displayVehicleData('Northern Clipper', vesselData, 'supply.jpg', 4);

end

%% DISPLAY CONTROL METHOD
function displayControlMethod()
    disp('--------------------------------------------------------------------');
    disp('MSS toolbox: Northern Clipper');
    disp('Linear model for stationkeeping and low-speed maneuvering');    
    disp('DP system: MIMO nonlinear PID controller for stationkeeping')
    disp('--------------------------------------------------------------------');
    disp('Simulating...');
end



