function SIMtanker()
% Simulate the 304.8 m ESSO OSAKA tanker in calm water. The nonlinear
% surge, sway, yaw, rudder, and shaft dynamics are integrated by RK4.
% The shared PID heading autopilot uses the straight-ahead rudder gain.
%
% North and east positions describe the model origin projected onto
% the design waterline. The autopilot uses heading and yaw rate.
%
% Dependencies:
%   tanker           - Nonlinear 3-DOF tanker model
%   headingAutopilot - PID heading control with a third-order reference model
%   rk4              - Fixed-step integration with a held actuator command
%
% Reference:
%   W. B. van Berlekom and T. A. Goddard (1972). Maneuvering of Large
%   Tankers. Transactions of SNAME, 80, 264-298.
%
% Author:    Thor I. Fossen
% Date:      2024-05-02
% Revisions:
%   2026-12-21: Clarify the analytical model and waterline convention.

close all;
clearvars;
clear headingAutopilot;

%% USER INPUTS
% Define simulation parameters
T_final = 2000;	        % Final simulation time (s)
h = 0.1;                % Sampling time (s)

water_depth = 100;      % Water depth (m)
psi_ref = deg2rad(5);   % Heading setpoint after the initial course hold
turn_time = 600;        % Start of the heading change (s)
n_c = 70;              % Shaft-speed command (rpm)
wn = 0.07;              % PID natural frequency (rad/s)
zeta = 0.9;             % Relative damping ratio
wn_d = 0.02;            % Reference-model natural frequency (rad/s)
r_max = deg2rad(0.2);   % Maximum desired yaw rate (rad/s)
U_design = 7.1;         % Controller design speed (m/s)
n_design = 70;          % Controller design shaft speed (rpm)

% State x = [u v r x y psi delta n]' and straight-ahead steering gains.
x = [7 0 0 0 0 0 0 60]';
x_design = [U_design 0 0 0 0 0 0 n_design]';
[~, ~, steering] = tanker(x_design, [0 n_design water_depth]);
tauN_max = steering.K_delta * steering.delta_max;

% Time vector initialization
t = 0:h:T_final;                % Time vector from 0 to T_final          
nTimeSteps = length(t);         % Number of time steps

% Display simulation options
displayControlMethod();

%% MAIN LOOP
simdata = zeros(nTimeSteps, length(x)+4);
                
for i=1:nTimeSteps

    r   = x(3);
    psi = x(6);
    
    psi_ref_i = 0;
    if t(i) >= turn_time
        psi_ref_i = psi_ref;
    end
    tauN = headingAutopilot(psi, r, psi_ref_i, r_max, ...
        steering.M66, wn, zeta, h, wn_d, tauN_max);
    % The physical rudder angle is opposite to the positive yaw command.
    delta_c = sat(-tauN / steering.K_delta, steering.delta_max);
    ui = [delta_c n_c water_depth];

    simdata(i,:) = [x', hypot(x(1), x(2)), psi_ref_i, delta_c, n_c];
    x = rk4(@tanker, h, x, ui);

end

%% PLOTS
scrSz = get(0, 'ScreenSize'); % Returns [left bottom width height]

u     = simdata(:,1); 
v     = simdata(:,2);          
r     = rad2deg(simdata(:,3));   
x     = simdata(:,4);
y     = simdata(:,5);
psi   = rad2deg(simdata(:,6));
delta = rad2deg(simdata(:,7));
n     = simdata(:,8);
U     = simdata(:,9);
psi_ref = rad2deg(simdata(:,10));
delta_c = rad2deg(simdata(:,11));
n_c = simdata(:,12);

% North-East positions
figure(1); 
set(gcf, 'Position', [1, 1, 0.5*scrSz(3), scrSz(4)]);
plot(y,x)
grid,axis('equal'),xlabel('East'),ylabel('North'),title('Ship position (m)')
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)

% Ship speed, yaw rate, yaw angle, rudder angle, and propeller speed
figure(2); 
set(gcf,'Position',[scrSz(3)/2,1,scrSz(3)/2.5,scrSz(4)]);
subplot(321),plot(t,r),xlabel('Time (s)')
title('Yaw rate r (deg/s)'),grid
subplot(322),plot(t,U),xlabel('Time (s)')
title('Speed U (m/s)'),grid
subplot(323),plot(t,psi,t,psi_ref),xlabel('Time (s)')
title('Heading (deg)'),legend('Measured','Setpoint'),grid
subplot(325),plot(t,delta,t,delta_c),xlabel('Time (s)')
title('Rudder angle (deg)'),legend('Actual','Command'),grid
subplot(326),plot(t,n,t,n_c),xlabel('Time (s)')
title('Propeller speed (rpm)'),legend('Actual','Command'),grid
set(findall(gcf,'type','line'),'linewidth',2)
set(findall(gcf,'type','text'),'FontSize',14)
set(findall(gcf,'type','legend'),'FontSize',14)

% Display the vessel data and an image of the vessel
vesselData = {...
    'Length', '304.8 m',...
    'Beam', '47.17 m',...
    'Draft to design waterline ', '18.46 m',...    
    'Mass', '225 500 tonnes',...
    'Volume displacement', '220 000 m3',...
    'Nominal speed', '16 knots',...
    'Max rudder angle', '10 deg',...
    'Max propeller speed', '80 RPM'};
displayVehicleData('ESSO OSAKA', vesselData, 'tanker.jpg', 3);

end

%% DISPLAY CONTROL METHOD
function displayControlMethod()
    disp('--------------------------------------------------------------------');
    disp('MSS toolbox: Esso 190 000 dwt Tanker');
    disp('PID heading autopilot, RK4 integration');
    disp('--------------------------------------------------------------------');
    disp('Simulating...');
end

