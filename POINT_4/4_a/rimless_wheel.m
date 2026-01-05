clc
close all
clear all

% Set LaTeX interpreter as default
set(0,'DefaultTextInterpreter','latex');
set(0,'DefaultAxesTickLabelInterpreter','latex');
set(0,'DefaultLegendInterpreter','latex');

% Parameters
g = 9.81;          % gravity (m/s^2)
l = 1.0;           % leg length (m) %%MODIFY HERE%% 
alpha = pi/8;      % half inter-leg angle (rad) %%MODIFY HERE%% 
gamma = 0.08;      % slope angle (rad) %%MODIFY HERE%% 

% Range of initial angular velocities to explore
thetadot_range = -2.5:0.01:2.5;  % From -2.5 to 2.5 rad/s with 0.01 steps

% Create directory for saving plots
if ~exist('rimless_wheel_plots', 'dir')
    mkdir('rimless_wheel_plots');
end

% Storage for basin analysis
basin_data = [];
attractor_types = {};
simulation_results = cell(length(thetadot_range), 1);

% Main exploration loop
fprintf('Starting systematic exploration of %d initial conditions...\n', length(thetadot_range));

for idx = 1:length(thetadot_range)
    thetadot0 = thetadot_range(idx);
    
    fprintf('Simulating initial velocity: %.2f rad/s (%d/%d)\n', thetadot0, idx, length(thetadot_range));
    
    % Initial conditions
    if (thetadot0 >= 0)
        theta0 = gamma-alpha;
    else
        theta0 = gamma+alpha;
    end
    double_support = 0;
    y0 = [theta0; thetadot0];
    
    % Simulation settings
    t0 = 0; %initial time
    tf = 25; %final time
    dt = 0.01; %max step time
    
    % Time/state storage
    T = [];
    Y = [];
    
    % Run simulation
    while t0 < tf
        options = odeset('Events', @(t, y) impact_event(t, y, alpha,gamma), 'MaxStep', dt);
        [t, y, te, ye, ie] = ode45(@(t, y) dynamics(t, y, g, l, double_support), [t0 tf], y0, options);
        
        T = [T; t];
        Y = [Y; y];
        if ~isempty(te)
            [y0,double_support] = impact_map(ye, alpha,g,l); % apply impact map
            t0 = te;
        else
            break;
        end
    end
    
    % Analyze attractor type and characteristics
    if length(T) < 10
        attractor_type = 'Unknown';
        equilibrium_point = [];
        limit_cycle_data = [];
        period = NaN;
        amplitude = NaN;
    else
        % Analyze final portion of trajectory (last 20% or last 5 seconds)
        final_time_threshold = max(T(end) - 5, 0.8 * T(end));
        final_time_window = T >= final_time_threshold;
        final_theta = Y(final_time_window, 1);
        final_thetadot = Y(final_time_window, 2);
        
        % Check if system has stopped (both position and velocity near zero)
        if std(final_theta) < 0.01 && std(final_thetadot) < 0.01 && ...
           abs(mean(final_thetadot)) < 0.05
            attractor_type = 'Stop';
            equilibrium_point = [mean(final_theta), mean(final_thetadot)];
            limit_cycle_data = [];
            period = NaN;
            amplitude = 0;
        else
            % Assume it's a limit cycle and measure its characteristics
            attractor_type = 'Limit_Cycle';
            equilibrium_point = [];
            
            % Extract limit cycle data (last portion of trajectory)
            limit_cycle_data = Y(final_time_window, :);
            amplitude = std(final_theta); % Rough measure of oscillation amplitude
            
            % Estimate period by finding peaks in velocity
            [~, peak_indices] = findpeaks(final_thetadot, 'MinPeakDistance', 10);
            if length(peak_indices) > 2
                peak_times = T(final_time_window);
                peak_times = peak_times(peak_indices);
                period = mean(diff(peak_times));
            else
                period = NaN;
            end
        end
    end
    
    % Store simulation results for later analysis
    simulation_results{idx} = struct('T', T, 'Y', Y, 'thetadot0', thetadot0, ...
                                    'equilibrium_point', equilibrium_point, ...
                                    'limit_cycle_data', limit_cycle_data, ...
                                    'attractor_type', attractor_type);
    
    % Store basin analysis data
    basin_data = [basin_data; thetadot0, amplitude, period];
    attractor_types{idx} = attractor_type;
    
    % Create and save plots for this simulation
    figure('Visible', 'off', 'Position', [100, 100, 1200, 500]);
    
    % Time history plot
    subplot(1, 2, 1);
    plot(T, Y(:,1), 'b', 'DisplayName', '$\theta$ (rad)', 'LineWidth', 1.5);
    hold on;
    plot(T, Y(:,2), 'r', 'DisplayName', '$\dot{\theta}$ (rad/s)', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('State');
    title(sprintf('Time History - Initial $\\dot{\\theta}_0$ = %.2f rad/s', thetadot0));
    legend('show');
    grid on;
    
    % Phase portrait
    subplot(1, 2, 2);
    plot(Y(:,1), Y(:,2), 'b', 'LineWidth', 1.5);
    hold on;
    plot(Y(1,1), Y(1,2), 'go', 'Marker','o','MarkerSize',8,'MarkerFaceColor','g','DisplayName','Start');
    plot(Y(end,1), Y(end,2), 'ro', 'Marker','s','MarkerSize',8,'MarkerFaceColor','r','DisplayName','End');
    
    % Plot equilibrium point if system stops
    if strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        plot(equilibrium_point(1), equilibrium_point(2), 'ko', 'Marker','*', ...
             'MarkerSize',12, 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
             'DisplayName','Equilibrium', 'LineWidth', 2);
    end
    
    % Plot limit cycle if identified
    if strcmp(attractor_type, 'Limit_Cycle') && ~isempty(limit_cycle_data)
        plot(limit_cycle_data(:,1), limit_cycle_data(:,2), 'm--', 'LineWidth', 3, ...
             'DisplayName','Limit Cycle');
        % Mark the start of the cycle
        plot(limit_cycle_data(1,1), limit_cycle_data(1,2), 'mo', 'Marker','diamond', ...
             'MarkerSize',8, 'MarkerFaceColor','m', 'MarkerEdgeColor','k', ...
             'DisplayName','Cycle Start');
    end
    
    xlabel('$\theta$ (rad)');
    ylabel('$\dot{\theta}$ (rad/s)');
    title('Phase Portrait');
    legend('show', 'Location', 'southwest');
    grid on;
    
    % Add text annotation with characteristics
    if strcmp(attractor_type, 'Limit_Cycle') && ~isnan(period)
        text(0.02, 0.98, sprintf('Period: %.2f s\nAmplitude: %.3f rad', period, amplitude), ...
             'Units', 'normalized', 'VerticalAlignment', 'top', ...
             'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    elseif strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        text(0.02, 0.98, sprintf('Equilibrium: (%.3f, %.3f)', equilibrium_point(1), equilibrium_point(2)), ...
             'Units', 'normalized', 'VerticalAlignment', 'top', ...
             'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    end
    
    % Save the plot in EPS format
    filename = sprintf('rimless_wheel_plots/simulation_%03d_thetadot_%.2f.eps', idx, thetadot0);
    print(gcf, filename, '-depsc2');
    close(gcf);
end

% Create basin of attraction summary plot
figure('Position', [100, 100, 1200, 800]);

% Plot 1: Basin map - Fixed legend colors
subplot(2, 2, 1);
stop_indices = strcmp(attractor_types, 'Stop');
cycle_indices = strcmp(attractor_types, 'Limit_Cycle');
unknown_indices = strcmp(attractor_types, 'Unknown');

% Plot each type separately with distinct colors
if any(stop_indices)
    scatter(thetadot_range(stop_indices), ones(sum(stop_indices), 1), 100, [1, 0, 0], 'filled', 's', 'DisplayName', 'Stop');
    hold on;
end
if any(cycle_indices)
    scatter(thetadot_range(cycle_indices), ones(sum(cycle_indices), 1), 100, [0, 0, 1], 'filled', 's', 'DisplayName', 'Limit Cycle');
    hold on;
end
if any(unknown_indices)
    scatter(thetadot_range(unknown_indices), ones(sum(unknown_indices), 1), 100, [0.5, 0.5, 0.5], 'filled', 's', 'DisplayName', 'Unknown');
    hold on;
end

xlabel('Initial Angular Velocity (rad/s)');
ylabel('Attractor Type');
title('Basin of Attraction Map');
ylim([0.5, 1.5]);
yticks([]);
grid on;
legend('show');

% Plot 2: Amplitude vs initial velocity
subplot(2, 2, 2);
valid_cycles = ~isnan(basin_data(:, 2)) & basin_data(:, 2) > 0;
if any(valid_cycles)
    scatter(basin_data(valid_cycles, 1), basin_data(valid_cycles, 2), 50, 'filled');
end
xlabel('Initial Angular Velocity (rad/s)');
ylabel('Oscillation Amplitude (rad)');
title('Limit Cycle Amplitude');
grid on;

% Plot 3: Period vs initial velocity
subplot(2, 2, 3);
valid_periods = ~isnan(basin_data(:, 3));
if any(valid_periods)
    scatter(basin_data(valid_periods, 1), basin_data(valid_periods, 3), 50, 'filled');
end
xlabel('Initial Angular Velocity (rad/s)');
ylabel('Period (s)');
title('Limit Cycle Period');
grid on;

% Plot 4: Summary statistics
subplot(2, 2, 4);
stop_count = sum(strcmp(attractor_types, 'Stop'));
cycle_count = sum(strcmp(attractor_types, 'Limit_Cycle'));
unknown_count = sum(strcmp(attractor_types, 'Unknown'));

bar([1, 2, 3], [stop_count, cycle_count, unknown_count]);
xticklabels({'Stop', 'Limit Cycle', 'Unknown'});
ylabel('Count');
title('Attractor Type Distribution');
grid on;

% Add text summary
text(0.02, 0.98, sprintf('Total simulations: %d\nStop: %d (%.1f\\%%)\nLimit Cycles: %d (%.1f\\%%)', ...
     length(attractor_types), stop_count, 100*stop_count/length(attractor_types), ...
     cycle_count, 100*cycle_count/length(attractor_types)), ...
     'Units', 'normalized', 'VerticalAlignment', 'top', ...
     'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');

% Save summary plot in EPS format
print(gcf, 'rimless_wheel_plots/basin_analysis_summary.eps', '-depsc2');

% Create detailed attractor analysis plots
fprintf('\nCreating detailed attractor analysis...\n');
create_attractor_analysis(simulation_results, attractor_types);

% Create MP4 animations for selected cases
fprintf('\nCreating MP4 animations for representative cases...\n');

% Select representative cases for animation
stop_indices_list = find(strcmp(attractor_types, 'Stop'));
cycle_indices_list = find(strcmp(attractor_types, 'Limit_Cycle'));

cases_to_animate = [];
if ~isempty(stop_indices_list)
    cases_to_animate(end+1) = stop_indices_list(1); % First stopping case
end
if ~isempty(cycle_indices_list)
    cases_to_animate(end+1) = cycle_indices_list(1); % First limit cycle case
    if length(cycle_indices_list) > 1
        cases_to_animate(end+1) = cycle_indices_list(end); % Last limit cycle case
    end
end

for case_idx = cases_to_animate
    create_wheel_animation_mp4(simulation_results{case_idx}, alpha, l, gamma, case_idx);
end

fprintf('\nAnalysis complete! Check the rimless_wheel_plots folder for all results.\n');
fprintf('Summary: Found %d stopping cases and %d limit cycle cases.\n', stop_count, cycle_count);

% Print basin analysis summary
fprintf('\nBasin of Attraction Analysis:\n');
fprintf('================================\n');
current_type = '';
range_start = thetadot_range(1);
for i = 1:length(attractor_types)
    if ~strcmp(attractor_types{i}, current_type)
        if i > 1
            fprintf('  %.2f to %.2f rad/s: %s\n', range_start, thetadot_range(i-1), current_type);
        end
        current_type = attractor_types{i};
        range_start = thetadot_range(i);
    end
end
fprintf('  %.2f to %.2f rad/s: %s\n', range_start, thetadot_range(end), current_type);

%% Function definitions

function dydt = dynamics(~, y, g, l, ds)
    theta = y(1);
    thetadot = y(2);
    if (~ds)
        dtheta = thetadot;
        dthetadot = (g/l) * sin(theta);
    else
        dtheta = 0;
        dthetadot = 0;
    end
    dydt = [dtheta; dthetadot];
end

function [value, isterminal, direction] = impact_event(~, y, alpha,gamma)
    value = [y(1)-alpha-gamma; y(1)-gamma+alpha];% Trigger when theta = gamma+alpha
                                     %Trigger when theta = gamma-alpha
    isterminal = [1;1];         % Stop the integration
    direction = [1;-1];          % Detect only when increasing
end

function [yplus,ds] = impact_map(y_minus, alpha,g,l)%minus: before impact time; plus: after impact time
    if (y_minus(2)>=0)
        theta_plus = y_minus(1)-2*alpha;
    else
        theta_plus = y_minus(1)+2*alpha;
    end
    thetadot_plus = cos(2*alpha) * y_minus(2);
    if (thetadot_plus < 0.01*sqrt(g/l) && thetadot_plus >-0.01*sqrt(g/l)) 
        thetadot_plus = 0;
        ds = 1;
    else
        ds = 0;
    end
    yplus = [theta_plus; thetadot_plus];
end

function create_wheel_animation_mp4(sim_result, alpha, l, gamma, case_idx)
    % Create MP4 animation of the rimless wheel motion
    T = sim_result.T;
    Y = sim_result.Y;
    thetadot0 = sim_result.thetadot0;
    
    % Downsample for smoother animation (every 10th point)
    step = max(1, floor(length(T)/200)); % Limit to ~200 frames
    T_anim = T(1:step:end);
    Y_anim = Y(1:step:end, :);
    
    % Create figure for animation
    fig = figure('Position', [100, 100, 800, 600]);
    
    % Set up the plot
    axis equal;
    xlim([-2*l, 2*l]);
    ylim([-0.5*l, 2*l]);
    xlabel('Horizontal Position');
    ylabel('Vertical Position');
    title(sprintf('Rimless Wheel Animation - Initial $\\dot{\\theta}_0$ = %.2f rad/s', thetadot0));
    grid on;
    hold on;
    
    % Draw the inclined ground
    ground_x = [-3*l, 3*l];
    ground_y = [-3*l*tan(gamma), 3*l*tan(gamma)];
    plot(ground_x, ground_y, 'k-', 'LineWidth', 3, 'DisplayName', 'Ground');
    
    % Initialize wheel graphics objects
    hub = plot(0, 0, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'black');
    legs = gobjects(1, round(2*pi/(2*alpha))); % Number of legs
    
    % Create leg objects
    n_legs = round(2*pi/(2*alpha));
    for i = 1:n_legs
        legs(i) = plot([0, 0], [0, 0], 'b-', 'LineWidth', 2);
    end
    
    % Prepare video writer
    filename = sprintf('rimless_wheel_plots/animation_case_%03d.mp4', case_idx);
    v = VideoWriter(filename, 'MPEG-4');
    v.FrameRate = 20; % Set frame rate
    v.Quality = 95; % Set quality
    open(v);
    
    % Animation loop
    for frame = 1:length(T_anim)
        theta = Y_anim(frame, 1);
        
        % Calculate hub position (assuming rolling constraint)
        hub_x = (T_anim(frame) * 0.1); % Simple forward motion
        hub_y = hub_x * tan(gamma) + l * cos(theta);
        
        % Update hub position
        set(hub, 'XData', hub_x, 'YData', hub_y);
        
        % Update legs
        for i = 1:n_legs
            leg_angle = theta + (i-1) * 2 * alpha;
            leg_end_x = hub_x + l * sin(leg_angle);
            leg_end_y = hub_y - l * cos(leg_angle);
            
            set(legs(i), 'XData', [hub_x, leg_end_x], 'YData', [hub_y, leg_end_y]);
        end
        
        % Adjust view to follow the wheel
        xlim([hub_x - 2*l, hub_x + 2*l]);
        
        drawnow;
        
        % Capture frame for MP4
        frame_img = getframe(fig);
        writeVideo(v, frame_img);
    end
    
    % Close video writer and figure
    close(v);
    close(fig);
    fprintf('MP4 animation saved: %s\n', filename);
end

function create_attractor_analysis(simulation_results, attractor_types)
    % Create detailed analysis of identified attractors
    
    % Find unique attractors
    stop_cases = find(strcmp(attractor_types, 'Stop'));
    cycle_cases = find(strcmp(attractor_types, 'Limit_Cycle'));
    
    if ~isempty(stop_cases)
        % Analyze equilibrium points (console output only)
        eq_points = [];
        for i = 1:length(stop_cases)
            idx = stop_cases(i);
            eq_point = simulation_results{idx}.equilibrium_point;
            if ~isempty(eq_point)
                eq_points = [eq_points; eq_point];
            end
        end
        
        fprintf('Found %d equilibrium points\n', size(eq_points, 1));
        if ~isempty(eq_points)
            fprintf('Equilibrium locations:\n');
            for i = 1:size(eq_points, 1)
                fprintf('  Point %d: theta = %.4f rad, theta_dot = %.4f rad/s\n', ...
                        i, eq_points(i,1), eq_points(i,2));
            end
        end
    end
    
    if ~isempty(cycle_cases)
        % Plot representative limit cycles
        figure('Position', [100, 100, 1200, 800]);
        
        % Select up to 6 representative cycles
        n_cycles_to_plot = min(6, length(cycle_cases));
        cycle_indices = round(linspace(1, length(cycle_cases), n_cycles_to_plot));
        
        colors = lines(n_cycles_to_plot);
        
        for i = 1:n_cycles_to_plot
            subplot(2, 3, i);
            idx = cycle_cases(cycle_indices(i));
            
            Y = simulation_results{idx}.Y;
            limit_cycle = simulation_results{idx}.limit_cycle_data;
            
            % Plot full trajectory
            plot(Y(:,1), Y(:,2), 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
            hold on;
            
            % Plot limit cycle
            if ~isempty(limit_cycle)
                plot(limit_cycle(:,1), limit_cycle(:,2), 'Color', colors(i,:), ...
                     'LineWidth', 3, 'DisplayName', 'Limit Cycle');
                plot(limit_cycle(1,1), limit_cycle(1,2), 'o', 'Color', colors(i,:), ...
                     'MarkerSize', 8, 'MarkerFaceColor', colors(i,:), ...
                     'DisplayName', 'Cycle Start');
            end
            
            xlabel('$\theta$ (rad)');
            ylabel('$\dot{\theta}$ (rad/s)');
            title(sprintf('$\\dot{\\theta}_0$ = %.1f rad/s', simulation_results{idx}.thetadot0));
            grid on;
            legend('show');
        end
        
        sgtitle('Representative Limit Cycles');
        
        % Save limit cycle analysis
        print(gcf, 'rimless_wheel_plots/limit_cycle_analysis.eps', '-depsc2');
        
        fprintf('Found %d limit cycles\n', length(cycle_cases));
    end
end