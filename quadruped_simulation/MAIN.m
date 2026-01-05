% Representation-Free Model Predictive Control for Dynamic Quadruped Panther
% Author: Yanran Ding
% Last modified: 2020/12/21
% 
% Code accompanying the paper:
% Yanran Ding, Abhishek Pandala, Chuanzheng Li, Young-Ha Shin, Hae-Won Park
% "Representation-Free Model Predictive Control for Dynamic Motions in Quadrupeds"
% Transactions on Robotics
% 
% preprint available at: https://arxiv.org/abs/2012.10002
% video available at: https://www.youtube.com/watch?v=iMacEwQisoQ&t=101s

%% Initialization
clear all; close all; clc
addpath fcns fcns_MPC

%% Parameters Configuration
% Gait selection: 0-trot; 1-bound; 2-pacing 3-gallop; 4-trot run; 5-crawl
gait = 1; 
p = get_params(gait);

% Animation and visualization settings
p.playSpeed = 1;        % Animation playback speed (1 = real-time, >1 = faster)
p.flag_movie = 1;       % 1 = create MP4 video, 0 = no video recording

% Simulation parameters
dt_sim = p.simTimeStep;
SimTimeDuration = 4.5;  % Total simulation time [seconds]
MAX_ITER = floor(SimTimeDuration/p.simTimeStep);

% Desired trajectory parameters
p.acc_d = 1;            % Desired acceleration
p.vel_d = [0.5; 0];     % Desired velocity [vx; vy] in m/s
p.yaw_d = 0;            % Desired yaw angle

fprintf('=== Quadruped Robot MPC Simulation ===\n');
fprintf('Gait type: %d\n', gait);
fprintf('Simulation duration: %.1f seconds\n', SimTimeDuration);
fprintf('Time step: %.4f seconds\n', dt_sim);
fprintf('Total iterations: %d\n', MAX_ITER);
fprintf('Desired forward velocity: %.2f m/s\n', p.vel_d(1));

%% Model Predictive Control Setup
% Initialize robot state based on gait type
% Xt = [pc dpc vR wb pf]': [30,1] state vector
% pc: center of mass position (3x1)
% dpc: center of mass velocity (3x1) 
% vR: rotation matrix vectorized (9x1)
% wb: angular velocity in body frame (3x1)
% pf: foot positions (12x1, 4 legs × 3 coordinates)

if gait == 1
    % Special initialization for bounding gait
    [p, Xt, Ut] = fcn_bound_ref_traj(p);
    fprintf('Initialized for bounding gait\n');
else
    % Standard initialization for other gaits
    [Xt, Ut] = fcn_gen_XdUd(0, [], [1;1;1;1], p);
    fprintf('Initialized for standard gait\n');
end

% Initialize time variables
tstart = 0;
tend = dt_sim;

% Initialize logging arrays
[tout, Xout, Uout, Xdout, Udout, Uext, FSMout] = deal([]);

%% Main Simulation Loop
fprintf('\n=== Starting MPC Simulation ===\n');
h_waitbar = waitbar(0, 'Running MPC simulation...');
tic

for ii = 1:MAX_ITER
    % Create time vector for prediction horizon
    t_ = dt_sim * (ii-1) + p.Tmpc * (0:p.predHorizon-1);
    
    % Finite State Machine (FSM) - determines gait pattern and desired states
    if gait == 1
        % Bounding gait has special FSM logic
        [FSM, Xd, Ud, Xt] = fcn_FSM_bound(t_, Xt, p);
    else
        % Standard FSM for other gaits
        [FSM, Xd, Ud, Xt] = fcn_FSM(t_, Xt, p);
    end

    % Model Predictive Control (MPC) - solve optimization problem
    % This forms the quadratic programming (QP) problem:
    % min 0.5 * x' * H * x + g' * x
    % subject to: Aineq * x <= bineq
    %            Aeq * x = beq
    [H, g, Aineq, bineq, Aeq, beq] = fcn_get_QP_form_eta(Xt, Ut, Xd, Ud, p);

    % Solve the QP problem using qpSWIFT solver
    % The decision variable x represents the control inputs over the prediction horizon
    [zval, basic_info, adv_info] = qpSWIFT(sparse(H), g, sparse(Aeq), beq, sparse(Aineq), bineq);
    
    % Check if QP solver succeeded
    if basic_info.ExitFlag ~= 1
        warning('QP solver did not converge optimally at iteration %d', ii);
    end
    
    % Update control inputs with the first step of the optimal solution
    % This implements the receding horizon principle of MPC
    Ut = Ut + zval(1:12);
    
    % Apply external disturbances (if any)
    [u_ext, p_ext] = fcn_get_disturbance(tstart, p);
    p.p_ext = p_ext;        % Position where external force is applied
    u_ext = 0 * u_ext;      % Set to zero for no disturbance
    
    % Simulate robot dynamics for one time step
    % This integrates the nonlinear dynamics using ODE45
    [t, X] = ode45(@(t,X)dynamics_SRB(t, X, Ut, Xd, 0*u_ext, p), [tstart, tend], Xt);
    
    % Update state for next iteration
    Xt = X(end, :)';
    tstart = tend;
    tend = tstart + dt_sim;
    
    % Log simulation data for analysis and visualization
    lent = length(t(2:end));
    tout = [tout; t(2:end)];
    Xout = [Xout; X(2:end, :)];
    Uout = [Uout; repmat(Ut', [lent, 1])];
    Xdout = [Xdout; repmat(Xd(:, 1)', [lent, 1])];
    Udout = [Udout; repmat(Ud(:, 1)', [lent, 1])];
    Uext = [Uext; repmat(u_ext', [lent, 1])];
    FSMout = [FSMout; repmat(FSM', [lent, 1])];
    
    % Update progress bar
    if mod(ii, 10) == 0
        waitbar(ii/MAX_ITER, h_waitbar, sprintf('MPC iteration %d/%d', ii, MAX_ITER));
    end
end

close(h_waitbar);
simulation_time = toc;
fprintf('Simulation completed!\n');
fprintf('Simulation time: %.2f seconds\n', simulation_time);
fprintf('Real-time factor: %.2fx\n', SimTimeDuration/simulation_time);

%% Performance Analysis
% Calculate some basic performance metrics
final_position = Xout(end, 1:3);
final_velocity = Xout(end, 4:6);
avg_velocity = mean(sqrt(sum(Xout(:, 4:6).^2, 2)));
distance_traveled = sqrt(sum((final_position(1:2) - Xout(1, 1:2)).^2));

fprintf('\n=== Performance Summary ===\n');
fprintf('Distance traveled: %.2f m\n', distance_traveled);
fprintf('Average velocity: %.2f m/s\n', avg_velocity);
fprintf('Final position: [%.2f, %.2f, %.2f] m\n', final_position);
fprintf('Final velocity: [%.2f, %.2f, %.2f] m/s\n', final_velocity);

[t, EA, EAd] = fig_animate_separated(tout, Xout, Uout, Xdout, Udout, Uext, p);


% Calculate tracking errors
pos_error = sqrt(sum((Xout(:,1:3) - Xdout(:,1:3)).^2, 2));
vel_error = sqrt(sum((Xout(:,4:6) - Xdout(:,4:6)).^2, 2));

fprintf('\n=== Tracking Performance ===\n');
fprintf('Average position error: %.4f m\n', mean(pos_error));
fprintf('Maximum position error: %.4f m\n', max(pos_error));
fprintf('Average velocity error: %.4f m/s\n', mean(vel_error));
fprintf('Maximum velocity error: %.4f m/s\n', max(vel_error));

