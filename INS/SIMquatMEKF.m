% This script simulates the Multiplicative Extended Kalman Filter (MEKF) for 
% quaternion attitude estimation (Markley and Crassidis, 2014). The MEKF uses
% high-rate inertial measurements from a 9-DOF inertial measurement unit 
% (IMU). The MEKF can be called either as a corrector (with new measurements) 
% or as a predictor (without new measurements). The corrector runs at the 
% slowest IMU sensor rate (typically, f_slow is 50 to 100 Hz for a commercial IMU 
% magnetometer), while the predictor runs at the high-rate IMU measurement 
% frequency (typically, f_fast is 500 to 2000 Hz). It is also possible to use a 
% scalar compass measurement (magnetic compass, gyrocompass, GNSS compass, etc.)
% instead of the 3-axis magnetometer measurements.
%
% Dependencies:
%   quatMEKF.m  - MEKF using reference vectors
%   magneticField.m - Magnetic field vectors for different cities
% 
% See also: SIMquatObserver.m (nonlinear quaternion-based observer)
%  
% References:
%   Crassidis, J. L., F. L. Markley and Y. Cheng (2007). Survey of Nonlinear 
%       Attitude Estimation Methods. Journal of Guidance, Control and Dynamics 
%       30(1), 12-28.
%
%   Markley, F. L. and J. L. Crassidis (2014). Fundamentals of Spacecraft 
%       Attitude Determination and Control, Volume 33 of Space Technology 
%       Library. Springer-Verlag, New York.
%
%   Fossen, T. I. (2027). Handbook of Marine Craft Hydrodynamics and
%       Motion Control. 3rd edition, John Wiley & Sons, Ltd., Chichester, UK.
%
% Author: Thor I. Fossen
% Date: 2025-11-05
% Revisions:

rng(1); 

% ==============================================================================
% Simulation parameters
% ==============================================================================
T_final = 60; % Final simulation time (s)
f_fast = 1000; % High-rate IMU measurement frequency (Hz)
f_slow = 100; % Low-rate magnetometer/compass measurement frequency (Hz)

% Sampling times in seconds
h_fast = 1/f_fast; % State propagation	 
h_slow = 1/f_slow; % Corrector

headingFlag = 1;  % 1: 3-axis magnetometer, 2: scalar compass
testSignalNo = 2; % INS test signal - 1: constant bias, 2: time-varying bias

% ==============================================================================
% MEKF initialization
% ==============================================================================
% Initial state estimates
quat_prd = [1 0 0 0]'; % 4x1 initial unit quaternion vector 
b_ars_prd = [0 0 0]';  % 3x1 initial ARS bias vector 

% MEKF state vector: x = [ax_g ay_g az_g bx_ars by_ars bz_ars]' (Gibbs vector/ARS bias)
Qd = diag([1 1 1 0.1 0.1 0.1]); % 6x6 process noise covariance matrix
P_prd = blkdiag(deg2rad(20)^2 * eye(3), 0.5^2 * eye(3)); % 6x6 initial state covariance matrix

 % Measurement covariance matrix
if headingFlag == 1
    Rd = 0.1*diag([1 1 1 1 1 1]); % 3x1 gravity and magnetic field vectors 
else 
    Rd = 0.1*diag([1 1 1 1]); % 3x1 gravity vector and 1x1 compass measurement 
end

% Angular rate bias time constant [s]. 
T_ars = 300; % Matches the Gauss-Markov gyro bias in test signal 2.
% Use T_ars = Inf for a random walk bias model

% ==============================================================================
% Initialization of INS signal generator
% ==============================================================================
% Magnetic field and latitude for Tokyo, see magneticField.m
[m_ref, l, mu, cityName] = magneticField(4);

% IMU biases
b_ars = [0.05 0.05 -0.1]';
   
% Initial values for signal generator
x = [zeros(1,6) zeros(1,3) zeros(1,3) b_ars']';	        

% ==============================================================================
% Display simulation parameters
% ==============================================================================
disp('---------------------------------------------------------------------------------');
disp('MSS toolbox: Multiplicative Extended Kalman Filter (MEKF) for attitude estimation');
disp(['IMU inertial measurements (specific force and ARS) at ',num2str(f_fast),' Hz']);
disp(['IMU magnetic field/compass measurements at ',num2str(f_slow),' Hz']);
disp(['Magnetic field reference vector for ', cityName, ' (>> type magneticField)']);
disp('---------------------------------------------------------------------------------');
disp('Simulating...');

% ==============================================================================
% Multirate scheduling
% ==============================================================================
% At most one slow measurement is processed per fast time step.
if f_slow > f_fast
    error('The aiding frequency f_slow must satisfy f_slow <= f_fast.');
end

slowIndex = 0; % Zero-based index of the next nominal slow measurement

% Tolerance for floating-point comparisons of coincident sample times
tol = 10 * eps(max(1, T_final));

% ==============================================================================
%% MAIN LOOP
% ==============================================================================
t = 0:h_fast:T_final;                % Fast time vector
k = 1;                               % Slow-sample storage index
N_slow = floor(T_final/h_slow) + 1;  % Number of slow samples

% Pre-allocate slow-rate storage (1 row per slow sample)
% Columns: [phi theta psi  b_ars(3)  quat_prd(4)  b_ars_prd(3)]
simdata = zeros(N_slow, 13); 

for i=1:length(t)
    
    % INS signal generator
    [x, f_imu, w_imu, m_imu] = insSignal(x,h_fast,t(i),mu,m_ref,testSignalNo);
    phi = x(10); 
    theta = x(11);
    psi = x(12);
    b_ars = x(13:15);

    % Determine whether a new slow measurement is available
    newSlowMeasurement = t(i) + tol >= slowIndex * h_slow;

    if newSlowMeasurement
        switch headingFlag
            case 1 % Heading from magnetometer measurement
                imu_meas = [f_imu' w_imu' m_imu'];

            case 2 % Heading from compass measurement
                imu_meas = [f_imu' w_imu' psi];
        end

        slowIndex = slowIndex + 1;

    else % No new magnetometer/compass measurement
        imu_meas = [f_imu' w_imu'];
    end

    % Call the MEKF quaternion estimator
    [quat_prd, b_ars_prd, P_prd] = quatMEKF( ...
        quat_prd, b_ars_prd, P_prd, h_fast, Qd, Rd, T_ars, m_ref, imu_meas);
       
    % Store data at slow rate
    if newSlowMeasurement
        simdata(k,:) = [phi theta psi b_ars' quat_prd' b_ars_prd'];
        k = k + 1;
    end

end

% ==============================================================================
%% PLOTS         
% ==============================================================================
t_slow = (0:h_slow:T_final)';
phi = simdata(:,1); 
theta = simdata(:,2); 
psi = simdata(:,3); 
b_ars = simdata(:,4:6);  
quat_prd = simdata(:,7:10); 
b_ars_prd = simdata(:,11:13); 

phi_prd = zeros(N_slow,1); 
theta_prd = zeros(N_slow,1); 
psi_prd = zeros(N_slow,1);
for i = 1:N_slow
    [phi_prd(i), theta_prd(i), psi_prd(i)] = q2euler(quat_prd(i,:));
end

% Convert estimated quaternions to Euler angles
euler_prd = zeros(N_slow,3);
for i = 1:N_slow
    [euler_prd(i,1), euler_prd(i,2), euler_prd(i,3)] = ...
        q2euler(quat_prd(i,:));
end

% Store results for comparison
MEKFresults.name = 'MEKF';
MEKFresults.t = t_slow;
MEKFresults.euler = [phi theta psi];
MEKFresults.euler_est = euler_prd;
MEKFresults.b_ars = b_ars;
MEKFresults.b_ars_est = b_ars_prd;

% Figure 1
figure(1); figure(gcf);
subplot(311)
plot(t_slow, rad2deg(phi),t_slow,rad2deg(phi_prd)); 
xlabel('Time (s)'),title('Roll angle [deg]'),grid
legend('\phi', '\phi (estimate)', 'Location', 'northeast');

subplot(312)
plot(t_slow, rad2deg(theta),t_slow,rad2deg(theta_prd)); 
xlabel('Time (s)'),title('Pitch angle [deg]'),grid
legend('\theta', '\theta (estimate)', 'Location', 'northeast');

subplot(313)
plot(t_slow, rad2deg(psi),t_slow,rad2deg(psi_prd)); 
xlabel('Time (s)'),title('Yaw angle [deg]'),grid
legend('\psi', '\psi (estimate)', 'Location', 'northeast');

set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',10)

% Figure 2
figure(2); figure(gcf);
subplot(311)
plot(t_slow, b_ars(:,1),t_slow,b_ars_prd(:,1)); 
xlabel('Time (s)'),title('ARS roll bias'),grid
legend('b_{x,ars}', 'b_{x,ars} (estimate)', 'Location', 'northeast');

subplot(312)
plot(t_slow, b_ars(:,2),t_slow,b_ars_prd(:,2)); 
xlabel('Time (s)'),title('ARS pitch bias'),grid
legend('b_{y,ars}', 'b_{y,ars} (estimate)', 'Location', 'northeast');

subplot(313)
plot(t_slow, b_ars(:,3),t_slow,b_ars_prd(:,3)); 
xlabel('Time (s)'),title('ARS yaw bias'),grid
legend('b_{z,ars}', 'b_{z,ars} (estimate)', 'Location', 'northeast');

set(findall(gcf,'type','line'),'linewidth',1.5)
set(findall(gcf,'type','text'),'FontSize',12)
set(findall(gcf,'type','legend'),'FontSize',10)
