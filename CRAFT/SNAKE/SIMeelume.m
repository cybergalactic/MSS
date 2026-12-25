function data = SIMeelume(T_final, draw, showPlots)
% SIMeelume simulates the nine-link Eelume underwater robot in an ocean
% current. The base pose and joint angles are controlled by quaternion
% and joint PID feedback with weighted pseudoinverse control allocation.
%
% SIMeelume(T_final, draw, showPlots) sets the duration in seconds and
% enables or disables live animation and result plots. The defaults are
% 500 s, true, and true. Use [] to keep an argument's default.
%
% data = SIMeelume(10, false, false) runs for 10 s without graphics.
% The returned time histories include time, state (see eelume), position,
% quaternion and joint references, integral errors, applied inputs, and
% the quaternion controller's hysteresis mode. Samples occupy rows.
%
% Author: Henrik M. Schmidt-Didlaukies
% Date:   2024-08-14
% Revisions:
%   2026-12-01: Integrated the simulation with the MSS toolbox.
%
% See also eelume.

if nargin < 1 || isempty(T_final)
    T_final = 500;
end
if nargin < 2 || isempty(draw)
    draw = true;
end
if nargin < 3 || isempty(showPlots)
    showPlots = true;
end
validateattributes(T_final, {'numeric'}, {'real','finite','scalar','nonnegative'});

%% USER INPUTS
h = 0.005;                 % Integration time step (s)
N_draw = 200;              % Samples between animation updates

% Constant ocean current in NED
Vc = 0.3;                  % Horizontal speed (m/s)
betaVc = deg2rad(170);      % Azimuth (rad)
vD_c = 0;                  % Positive-down component (m/s)

kc = eelume();
idx = kc.index;
n_joints = kc.n_joints;
pos_b = zeros(3,1);
quat_b = [1; 0; 0; 0];
theta = zeros(n_joints,1);
x = [zeros(6+n_joints,1); pos_b; quat_b; theta];

% Base PID gains and limits
k_p_b = [70; 70; 70; 100; 500; 500];
k_i_b = [10; 10; 10; 10; 20; 20];
k_d_b = [100; 100; 100; 50; 150; 150];
z_b_max = [30; 30; 30; 5; 40; 40];
f_pid_b_max = 100 * ones(6,1);

% Joint PID gains and limits
k_p_j = [250; 250; 500; 500; 500; 500; 250; 250];
k_i_j = [10; 10; 20; 20; 20; 20; 10; 10];
k_d_j = [100; 100; 200; 200; 200; 100; 100; 100];
z_j_max = [10; 10; 15; 15; 15; 15; 10; 10];
f_pid_j_max = 80 * ones(n_joints,1);

z = zeros(6+n_joints,1);
z_max = [z_b_max; z_j_max];
hysteresis_width = 0.1;
hysteresis_mode = 1;

% Relative weight for joint torques in control allocation
W_j = 10;
jointAllocation = [zeros(6,n_joints); eye(n_joints)] / sqrt(W_j);

% Position, orientation and joint setpoints (columns)
t_s = [0 100 200 300 400];  % Setpoint times (s)
pos_s = [0 0 0 0 10; 1 0 0 0 0; 0 0 1 0 0];
quat_s = [sqrt(2)/2 1 -sqrt(2)/2 1 1
          0         0  0         0 0
          0         0  0         0 0
          sqrt(2)/2 0  sqrt(2)/2 0 0];
theta_s = zeros(n_joints,numel(t_s));
theta_s(1:2:end,1) = pi/4;
theta_s(2:2:end,3) = pi/4;

% Reference filter states, time constants (s), and quaternion hysteresis
pos_d = pos_b;
quat_d = quat_b;
theta_d = theta;
T = 30;
Tq = 0.4*T;
hysteresis_width_f = 0.1;
hysteresis_mode_f = 1;

%% MAIN LOOP
data.time = (0:h:T_final)';
N = numel(data.time);
data.state = zeros(N,numel(x));
data.positionReference = zeros(N,3);
data.quaternionReference = zeros(N,4);
data.jointReference = zeros(N,n_joints);
data.integralError = zeros(N,numel(z));
data.appliedInput = zeros(N,n_joints+kc.n_thrusters);
data.hysteresisMode = zeros(N,1);

fprintf('Simulating Eelume for %.3g s with a %.3g s time step.\n', data.time(end), h);
if draw
    animation = figure('Name','Eelume link motion','NumberTitle','off');
    ax = axes('Parent',animation);
    hold(ax,'on');
    actualLine = plot3(ax,NaN,NaN,NaN,'o-','LineWidth',1.5);
    desiredLine = plot3(ax,NaN,NaN,NaN,'--','LineWidth',1.5);
    legend(ax,'Actual','Desired', 'Location', 'northeast');
    xlabel(ax,'East (m)');
    ylabel(ax,'North (m)');
    zlabel(ax,'Down (m)');
    grid(ax,'on');
    axis(ax,'equal');
    set(ax,'ZDir','reverse');
    view(ax,-25,30);
end

for i = 1:N
    t = data.time(i);
    nu_b = x(1:6);
    theta_dot = x(idx.jointRate);
    pos_b = x(idx.position);
    quat_b = x(idx.quaternion);
    theta = x(idx.jointAngle);

    if draw && (mod(i-1,N_draw) == 0 || i == N) && isgraphics(animation)
        drawRobot(actualLine, pos_b, quat_b, theta, kc);
        drawRobot(desiredLine, pos_d, quat_d, theta_d, kc);
        title(ax,sprintf('Eelume at %.1f / %.1f s', t, data.time(end)));
        xlim(ax,pos_b(2) + [-5 5]);
        ylim(ax,pos_b(1) + [-5 5]);
        zlim(ax,pos_b(3) + [-5 5]);
        drawnow;
    end

    % Pose and joint feedback
    pos_e = Rquat(quat_b)'*(pos_b-pos_d);
    quat_e = quatprod([quat_d(1); -quat_d(2:4)], quat_b);
    if hysteresis_mode*quat_e(1) <= -hysteresis_width
        hysteresis_mode = -hysteresis_mode;
    end
    baseError = [pos_e; hysteresis_mode*quat_e(2:4)];
    jointError = theta - theta_d;
    f_pid_b = sat(-k_p_b.*baseError - k_i_b.*z(1:6) - k_d_b.*nu_b, f_pid_b_max);
    f_pid_j = sat(-k_p_j.*jointError - k_i_j.*z(7:end) - k_d_j.*theta_dot, f_pid_j_max);

    % Use the SVD pseudoinverse because rank depends on joint configuration.
    B = [jointAllocation, eelumeThrusterMatrix(theta,kc)];
    u = pinv(B)*[f_pid_b; f_pid_j];
    u(1:n_joints) = u(1:n_joints)/sqrt(W_j);
    [xdot, uApplied] = eelume(x,u,kc,Vc,betaVc,vD_c);

    data.state(i,:) = x';
    data.positionReference(i,:) = pos_d';
    data.quaternionReference(i,:) = quat_d';
    data.jointReference(i,:) = theta_d';
    data.integralError(i,:) = z';
    data.appliedInput(i,:) = uApplied';
    data.hysteresisMode(i) = hysteresis_mode;
    if i == N
        break
    end

    % Euler propagation with projection onto the unit quaternion sphere
    x = euler2(xdot,x,h);
    x(idx.quaternion) = x(idx.quaternion)/norm(x(idx.quaternion));
    z = sat(euler2([baseError; jointError],z,h), z_max);

    % Reference filters
    j = find(t_s <= t,1,'last');
    pos_d = euler2((pos_s(:,j)-pos_d)/T,pos_d,h);
    theta_d = euler2((theta_s(:,j)-theta_d)/T,theta_d,h);
    quat_e_f = quatprod([quat_s(1,j); -quat_s(2:4,j)], quat_d);
    if hysteresis_mode_f*quat_e_f(1) <= -hysteresis_width_f
        hysteresis_mode_f = -hysteresis_mode_f;
    end
    quat_d = euler2(-Tquat(quat_d)*quat_e_f(2:4)*hysteresis_mode_f/Tq,quat_d,h);
    quat_d = quat_d/norm(quat_d);
end

if showPlots
    plotResults(data,kc);
end
end

function drawRobot(linkLine,pos_b,quat_b,theta,kc)
[pos, rot] = eelumeLinkPoses(pos_b,quat_b,theta,kc);
pos(:,end+1) = pos(:,end) + rot{end}(:,1)*kc.l(end);
set(linkLine,'XData',pos(2,:),'YData',pos(1,:),'ZData',pos(3,:));
end

function plotResults(data,kc)
t = data.time;
idx = kc.index;
nu_b = data.state(:,1:6);
theta_dot = data.state(:,idx.jointRate);
pos_b = data.state(:,idx.position);
theta = data.state(:,idx.jointAngle);

figure('Name','Eelume base velocity','NumberTitle','off');
velocityLabels = {'Surge (m/s)','Sway (m/s)','Heave (m/s)', ...
    'Roll rate (deg/s)','Pitch rate (deg/s)','Yaw rate (deg/s)'};
nu_b(:,4:6) = rad2deg(nu_b(:,4:6));
for j = 1:6
    subplot(3,2,j);
    plot(t,nu_b(:,j),'LineWidth',1.5);
    xlabel('Time (s)');
    ylabel(velocityLabels{j});
    grid on;
end

figure('Name','Eelume joint rates','NumberTitle','off');
nRows = ceil(kc.n_joints/2);
for j = 1:kc.n_joints
    subplot(nRows,2,j);
    plot(t,theta_dot(:,j),'LineWidth',1.5);
    xlabel('Time (s)');
    ylabel(sprintf('Joint %d (rad/s)',j));
    grid on;
end

figure('Name','Eelume base position','NumberTitle','off');
posLabels = {'North (m)','East (m)','Down (m)'};
for j = 1:3
    subplot(3,1,j);
    plot(t,pos_b(:,j),t,data.positionReference(:,j),'LineWidth',1.5);
    xlabel('Time (s)');
    ylabel(posLabels{j});
    grid on;
end
legend('Actual','Desired', 'Location', 'northeast');

figure('Name','Eelume base trajectory','NumberTitle','off');
subplot(2,1,1);
plot(pos_b(:,2),pos_b(:,1),'LineWidth',1.5);
xlabel('East (m)');
ylabel('North (m)');
axis equal;
grid on;
subplot(2,1,2);
plot3(pos_b(:,2),pos_b(:,1),pos_b(:,3),'LineWidth',1.5);
xlabel('East (m)');
ylabel('North (m)');
zlabel('Down (m)');
set(gca,'ZDir','reverse');
view(-25,30);
grid on;

% Euler angles are used for display. The dynamics use quaternions.
euler_b = zeros(numel(t),3);
euler_d = zeros(numel(t),3);
for i = 1:numel(t)
    [euler_b(i,1), euler_b(i,2), euler_b(i,3)] = q2euler(data.state(i,idx.quaternion));
    [euler_d(i,1), euler_d(i,2), euler_d(i,3)] = q2euler(data.quaternionReference(i,:));
end
figure('Name','Eelume base orientation','NumberTitle','off');
angleLabels = {'Roll (rad)','Pitch (rad)','Yaw (rad)'};
for j = 1:3
    subplot(3,1,j);
    plot(t,euler_b(:,j),t,euler_d(:,j),'LineWidth',1.5);
    xlabel('Time (s)');
    ylabel(angleLabels{j});
    grid on;
end
legend('Actual','Desired', 'Location', 'northeast');

figure('Name','Eelume joint angles','NumberTitle','off');
for j = 1:kc.n_joints
    subplot(nRows,2,j);
    plot(t,theta(:,j),t,data.jointReference(:,j),'LineWidth',1.5);
    xlabel('Time (s)');
    ylabel(sprintf('Joint %d (rad)',j));
    grid on;
end
legend('Actual','Desired', 'Location', 'northeast');
end
