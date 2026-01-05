clc
close all
clear all

% Set LaTeX interpreter as default
set(0,'DefaultTextInterpreter','latex');
set(0,'DefaultAxesTickLabelInterpreter','latex');
set(0,'DefaultLegendInterpreter','latex');

% Fixed parameters (from original simulation)
g = 9.81;          % gravity (m/s^2)
l = 1.0;           % leg length (m) - FIXED
alpha = pi/8;      % half inter-leg angle (rad) - FIXED
thetadot0 = 0.95;  % initial angular velocity (rad/s) - FIXED

% Parameter to vary: slope angle (gamma)
% Range from -0.2 to 0.3 radians (approximately -11.5° to +17.2°)
gamma_range = -0.2:0.02:0.3;  % Step size of 0.02 rad (about 1.15°)
fprintf('Analyzing slope angle parameter with %d values from %.3f to %.3f radians\n', ...
        length(gamma_range), gamma_range(1), gamma_range(end));
fprintf('This corresponds to angles from %.1f° to %.1f°\n', ...
        gamma_range(1)*180/pi, gamma_range(end)*180/pi);

% Create directory for saving plots
if ~exist('slope_angle_analysis_plots', 'dir')
    mkdir('slope_angle_analysis_plots');
end

% Storage for analysis results
results_data = [];
attractor_types = {};
simulation_results = cell(length(gamma_range), 1);

% Main parameter exploration loop
fprintf('Starting systematic exploration of slope angle parameter...\n');

for idx = 1:length(gamma_range)
    gamma = gamma_range(idx);
    
    fprintf('Simulating slope angle: %.3f rad (%.1f°) (%d/%d)\n', ...
            gamma, gamma*180/pi, idx, length(gamma_range));
    
    % Initial conditions (same logic as original)
    if (thetadot0 >= 0)
        theta0 = gamma - alpha;
    else
        theta0 = gamma + alpha;
    end
    double_support = 0;
    y0 = [theta0; thetadot0];
    
    % Simulation settings
    t0 = 0;
    tf = 25;
    dt = 0.01;
    
    % Time/state storage
    T = [];
    Y = [];
    
    % Run simulation with current slope angle
    while t0 < tf
        options = odeset('Events', @(t, y) impact_event(t, y, alpha, gamma), 'MaxStep', dt);
        [t, y, te, ye, ie] = ode45(@(t, y) dynamics(t, y, g, l, double_support, gamma), [t0 tf], y0, options);
        
        T = [T; t];
        Y = [Y; y];
        if ~isempty(te)
            [y0, double_support] = impact_map(ye, alpha, g, l);
            t0 = te;
        else
            break;
        end
    end
    
    % Analyze attractor type (same logic as original)
    if length(T) < 10
        attractor_type = 'Unknown';
        equilibrium_point = [];
        limit_cycle_data = [];
        period = NaN;
        amplitude = NaN;
        final_energy = NaN;
        mean_velocity = NaN;
    else
        % Analyze final portion of trajectory
        final_time_threshold = max(T(end) - 5, 0.8 * T(end));
        final_time_window = T >= final_time_threshold;
        final_theta = Y(final_time_window, 1);
        final_thetadot = Y(final_time_window, 2);
        
        % Calculate final energy and mean velocity for slope analysis
        final_kinetic = 0.5 * l^2 * mean(final_thetadot.^2);
        final_potential = -g * l * mean(cos(final_theta - gamma)); % Note: adjusted for slope
        final_energy = final_kinetic + final_potential;
        mean_velocity = mean(final_thetadot);
        
        if std(final_theta) < 0.01 && std(final_thetadot) < 0.01 && ...
           abs(mean(final_thetadot)) < 0.05
            attractor_type = 'Stop';
            equilibrium_point = [mean(final_theta), mean(final_thetadot)];
            limit_cycle_data = [];
            period = NaN;
            amplitude = 0;
        else
            attractor_type = 'Limit_Cycle';
            equilibrium_point = [];
            limit_cycle_data = Y(final_time_window, :);
            amplitude = std(final_theta);
            
            % Estimate period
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
    
    % Store results
    simulation_results{idx} = struct('T', T, 'Y', Y, 'gamma', gamma, ...
                                    'equilibrium_point', equilibrium_point, ...
                                    'limit_cycle_data', limit_cycle_data, ...
                                    'attractor_type', attractor_type, ...
                                    'final_energy', final_energy, ...
                                    'mean_velocity', mean_velocity);
    
    % Store analysis data with additional slope-specific information
    results_data = [results_data; gamma, amplitude, period, final_energy, mean_velocity];
    attractor_types{idx} = attractor_type;
    
    % Create individual simulation plot
    create_individual_plot(T, Y, gamma, attractor_type, equilibrium_point, ...
                          limit_cycle_data, period, amplitude, idx);
end

% Create comprehensive analysis plots using the improved function
create_parameter_analysis_plots(gamma_range, results_data, attractor_types, 'Slope Angle (rad)');

% Print detailed analysis summary and save to file
print_analysis_summary(gamma_range, attractor_types, results_data, 'slope angle');

fprintf('\nSlope angle parameter analysis complete!\n');
fprintf('Check the slope_angle_analysis_plots folder for all results.\n');
fprintf('Analysis summary saved to the plots folder.\n');

%% Function definitions

function dydt = dynamics(~, y, g, l, ds, gamma)
    % Dynamics function - modified to include gamma explicitly
    % This function computes the time derivatives of the state variables
    % for the rimless wheel on an inclined surface
    theta = y(1);      % Current angle of the stance leg
    thetadot = y(2);   % Current angular velocity
    
    if (~ds)  % Single support phase
        dtheta = thetadot;
        % The key modification: gravity component depends on (theta - gamma)
        % This accounts for the slope angle affecting the gravitational torque
        dthetadot = (g/l) * sin(theta - gamma);
    else      % Double support phase (robot has stopped)
        dtheta = 0;
        dthetadot = 0;
    end
    dydt = [dtheta; dthetadot];
end

function [value, isterminal, direction] = impact_event(~, y, alpha, gamma)
    % Impact event detection - detects when the swing leg hits the ground
    % The impact occurs when the stance leg angle reaches specific boundaries
    % relative to the slope angle gamma
    value = [y(1)-alpha-gamma; y(1)-gamma+alpha];  % Two possible impact conditions
    isterminal = [1;1];  % Both events terminate the integration
    direction = [1;-1];  % Direction of zero crossing for each event
end

function [yplus, ds] = impact_map(y_minus, alpha, g, l)
    % Impact map - computes the post-impact state from the pre-impact state
    % This implements the instantaneous leg exchange and velocity reduction
    % due to the inelastic collision with the ground
    
    if (y_minus(2) >= 0)  % Forward motion
        theta_plus = y_minus(1) - 2*alpha;  % New stance leg angle
    else                  % Backward motion
        theta_plus = y_minus(1) + 2*alpha;
    end
    
    % Velocity reduction due to impact (cosine rule from geometry)
    thetadot_plus = cos(2*alpha) * y_minus(2);
    
    % Check if velocity is too small - robot stops
    if (thetadot_plus < 0.01*sqrt(g/l) && thetadot_plus > -0.01*sqrt(g/l))
        thetadot_plus = 0;
        ds = 1;  % Enter double support (stopped) state
    else
        ds = 0;  % Continue in single support
    end
    
    yplus = [theta_plus; thetadot_plus];
end

function create_individual_plot(T, Y, gamma, attractor_type, equilibrium_point, ...
                               limit_cycle_data, period, amplitude, idx)
    % Create individual plot for each simulation showing time history and phase portrait
    % This helps visualize the behavior for each specific slope angle value
    
    figure('Visible', 'off', 'Position', [100, 100, 1200, 500]);
    
    % Time history plot - shows how angle and angular velocity evolve over time
    subplot(1, 2, 1);
    plot(T, Y(:,1), 'b', 'DisplayName', '$\theta$ (rad)', 'LineWidth', 1.5);
    hold on;
    plot(T, Y(:,2), 'r', 'DisplayName', '$\dot{\theta}$ (rad/s)', 'LineWidth', 1.5);
    % Add reference line for slope angle to show the baseline
    yline(gamma, 'k--', 'DisplayName', '$\gamma$ (slope)', 'LineWidth', 1);
    xlabel('Time (s)');
    ylabel('State');
    title(sprintf('Time History - Slope Angle $\\gamma$ = %.3f rad (%.1f°)', gamma, gamma*180/pi));
    legend('show');
    grid on;
    
    % Phase portrait - shows trajectory in state space (angle vs angular velocity)
    subplot(1, 2, 2);
    plot(Y(:,1), Y(:,2), 'b', 'LineWidth', 1.5);
    hold on;
    plot(Y(1,1), Y(1,2), 'go', 'Marker','o','MarkerSize',8,'MarkerFaceColor','g','DisplayName','Start');
    plot(Y(end,1), Y(end,2), 'ro', 'Marker','s','MarkerSize',8,'MarkerFaceColor','r','DisplayName','End');
    
    % Mark equilibrium points for stopped cases
    if strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        plot(equilibrium_point(1), equilibrium_point(2), 'ko', 'Marker','*', ...
             'MarkerSize',12, 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
             'DisplayName','Equilibrium', 'LineWidth', 2);
    end
    
    % Highlight limit cycle behavior
    if strcmp(attractor_type, 'Limit_Cycle') && ~isempty(limit_cycle_data)
        plot(limit_cycle_data(:,1), limit_cycle_data(:,2), 'm--', 'LineWidth', 3, ...
             'DisplayName','Limit Cycle');
        plot(limit_cycle_data(1,1), limit_cycle_data(1,2), 'mo', 'Marker','diamond', ...
             'MarkerSize',8, 'MarkerFaceColor','m', 'MarkerEdgeColor','k', ...
             'DisplayName','Cycle Start');
    end
    
    xlabel('$\theta$ (rad)');
    ylabel('$\dot{\theta}$ (rad/s)');
    title('Phase Portrait');
    legend('show', 'Location', 'southwest');
    grid on;
    
    % Add parameter-specific information as text annotations
    if strcmp(attractor_type, 'Limit_Cycle') && ~isnan(period)
        text(0.02, 0.98, sprintf('Period: %.2f s\nAmplitude: %.3f rad\nSlope: %.3f rad (%.1f°)', ...
             period, amplitude, gamma, gamma*180/pi), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
             'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    elseif strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        text(0.02, 0.98, sprintf('Equilibrium: (%.3f, %.3f)\nSlope: %.3f rad (%.1f°)', ...
             equilibrium_point(1), equilibrium_point(2), gamma, gamma*180/pi), 'Units', 'normalized', ...
             'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'EdgeColor', 'black', ...
             'Interpreter', 'latex');
    end
    
    % Save individual plot with descriptive filename
    filename = sprintf('slope_angle_analysis_plots/simulation_%03d_gamma_%.3f.eps', idx, gamma);
    print(gcf, filename, '-depsc2');
    close(gcf);
end

function create_parameter_analysis_plots(param_range, results_data, attractor_types, param_label)
    % Create comprehensive parameter analysis plots - IMPROVED VERSION
    % This function generates a comprehensive 8-subplot analysis showing various
    % relationships between the slope angle parameter and system behavior
    
    figure('Position', [100, 100, 1400, 1200]);
    
    % Plot 1: Parameter vs Attractor Type - Visual map of behavior types
    subplot(2, 4, 1);
    stop_indices = strcmp(attractor_types, 'Stop');
    cycle_indices = strcmp(attractor_types, 'Limit_Cycle');
    unknown_indices = strcmp(attractor_types, 'Unknown');
    
    % Create more informative scatter plot with color coding
    y_pos = ones(size(param_range));
    colors = zeros(length(param_range), 3);
    colors(stop_indices, :) = repmat([1, 0, 0], sum(stop_indices), 1);     % Red for Stop
    colors(cycle_indices, :) = repmat([0, 0, 1], sum(cycle_indices), 1);   % Blue for Limit Cycle
    colors(unknown_indices, :) = repmat([0.5, 0.5, 0.5], sum(unknown_indices), 1); % Gray for Unknown
    
    scatter(param_range, y_pos, 100, colors, 'filled');
    xlabel(param_label);
    ylabel('Attractor Type');
    title('Parameter vs Attractor Type');
    ylim([0.5, 1.5]);
    yticks([]);
    grid on;
    
    % Add manual legend for better clarity
    hold on;
    if any(stop_indices)
        scatter(NaN, NaN, 100, [1, 0, 0], 'filled', 's', 'DisplayName', 'Stop');
    end
    if any(cycle_indices)
        scatter(NaN, NaN, 100, [0, 0, 1], 'filled', 's', 'DisplayName', 'Limit Cycle');
    end
    if any(unknown_indices)
        scatter(NaN, NaN, 100, [0.5, 0.5, 0.5], 'filled', 's', 'DisplayName', 'Unknown');
    end
    legend('show');
    
    % Plot 2: Parameter vs Amplitude - WITH DATA VALIDATION
    subplot(2, 4, 2);
    valid_cycles = ~isnan(results_data(:, 2)) & results_data(:, 2) > 0;
    if any(valid_cycles)
        scatter(results_data(valid_cycles, 1), results_data(valid_cycles, 2), 50, 'filled');
        xlabel(param_label);
        ylabel('Oscillation Amplitude (rad)');
        title('Parameter vs Amplitude');
        grid on;
    else
        % If no valid data, show informative message
        text(0.5, 0.5, 'No Limit Cycles Found', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
             'FontSize', 12, 'FontWeight', 'bold');
        xlabel(param_label);
        ylabel('Oscillation Amplitude (rad)');
        title('Parameter vs Amplitude');
    end
    
    % Plot 3: Parameter vs Period - WITH DATA VALIDATION
    subplot(2, 4, 3);
    valid_periods = ~isnan(results_data(:, 3));
    if any(valid_periods)
        scatter(results_data(valid_periods, 1), results_data(valid_periods, 3), 50, 'filled');
        xlabel(param_label);
        ylabel('Period (s)');
        title('Parameter vs Period');
        grid on;
    else
        text(0.5, 0.5, 'No Periodic Motion Found', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
             'FontSize', 12, 'FontWeight', 'bold');
        xlabel(param_label);
        ylabel('Period (s)');
        title('Parameter vs Period');
    end
    
    % Plot 4: Parameter vs Final Energy - WITH IMPROVED SCALING
    subplot(2, 4, 4);
    valid_energy = ~isnan(results_data(:, 4));
    if any(valid_energy)
        scatter(results_data(valid_energy, 1), results_data(valid_energy, 4), 50, 'filled');
        xlabel(param_label);
        ylabel('Final Energy (J)');
        title('Parameter vs Final Energy');
        grid on;
        
        % Improve visualization if values are very close together
        energy_range = max(results_data(valid_energy, 4)) - min(results_data(valid_energy, 4));
        if energy_range < 1e-6
            ylim_center = mean(results_data(valid_energy, 4));
            ylim([ylim_center - 1e-6, ylim_center + 1e-6]);
        end
    end
    
    % Plot 5: Parameter vs Mean Velocity - Important for slope analysis
    subplot(2, 4, 5);
    valid_velocity = ~isnan(results_data(:, 5));
    if any(valid_velocity)
        scatter(results_data(valid_velocity, 1), results_data(valid_velocity, 5), 50, 'filled');
        xlabel(param_label);
        ylabel('Mean Angular Velocity (rad/s)');
        title('Slope vs Mean Velocity');
        grid on;
        yline(0, 'k--', 'Zero Velocity', 'LineWidth', 1);
    end
    
    % Plot 6: Energy vs Amplitude correlation - WITH DATA VALIDATION
    subplot(2, 4, 6);
    valid_both = valid_cycles & valid_energy;
    if any(valid_both)
        scatter(results_data(valid_both, 4), results_data(valid_both, 2), 50, 'filled');
        xlabel('Final Energy (J)');
        ylabel('Amplitude (rad)');
        title('Energy vs Amplitude');
        grid on;
    else
        text(0.5, 0.5, 'No Limit Cycle Data', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
             'FontSize', 12, 'FontWeight', 'bold');
        xlabel('Final Energy (J)');
        ylabel('Amplitude (rad)');
        title('Energy vs Amplitude');
    end
    
    % Plot 7: Slope vs Equilibrium Position - IMPROVED
    subplot(2, 4, 7);
    if any(stop_indices)
        % For Stop attractors, plot relationship with parameter
        stop_data = results_data(stop_indices, :);
        scatter(stop_data(:, 1), stop_data(:, 1), 50, 'filled', 'r');
        xlabel(strrep(param_label, ' (rad)', ''));
        ylabel('Equilibrium Position (rad)');
        title('Parameter vs Equilibrium');
        grid on;
        hold on;
        plot(param_range, param_range, 'k--', 'DisplayName', 'Reference Line');
        legend('show');
    else
        text(0.5, 0.5, 'No Equilibria Found', 'Units', 'normalized', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
             'FontSize', 12, 'FontWeight', 'bold');
        xlabel(strrep(param_label, ' (rad)', ''));
        ylabel('Equilibrium Position (rad)');
        title('Parameter vs Equilibrium');
    end
    
    % Plot 8: Summary statistics with percentages
    subplot(2, 4, 8);
    stop_count = sum(strcmp(attractor_types, 'Stop'));
    cycle_count = sum(strcmp(attractor_types, 'Limit_Cycle'));
    unknown_count = sum(strcmp(attractor_types, 'Unknown'));
    
    bar([1, 2, 3], [stop_count, cycle_count, unknown_count]);
    xticklabels({'Stop', 'Limit Cycle', 'Unknown'});
    ylabel('Count');
    title('Attractor Distribution');
    grid on;
    
    % Add percentages above bars for better interpretation
    total_sims = length(attractor_types);
    text(1, stop_count + 0.5, sprintf('%.1f%%', 100*stop_count/total_sims), ...
         'HorizontalAlignment', 'center');
    text(2, cycle_count + 0.5, sprintf('%.1f%%', 100*cycle_count/total_sims), ...
         'HorizontalAlignment', 'center');
    text(3, unknown_count + 0.5, sprintf('%.1f%%', 100*unknown_count/total_sims), ...
         'HorizontalAlignment', 'center');
    
    sgtitle(sprintf('Comprehensive Analysis: %s Parameter Study', param_label));
    
    % Save with parameter-specific filename
    param_name = lower(strrep(strrep(param_label, ' ', '_'), '(', ''));
    param_name = strrep(param_name, ')', '');
    filename = sprintf('slope_angle_analysis_plots/comprehensive_analysis_%s.eps', param_name);
    print(gcf, filename, '-depsc2');
end

function print_analysis_summary(param_range, attractor_types, results_data, param_name)
    % Print detailed analysis summary with slope-specific insights
    % This function creates both console output and a detailed text report
    
    report_filename = sprintf('slope_angle_analysis_plots/analysis_report_%s.txt', ...
                             datestr(now, 'yyyy-mm-dd_HH-MM-SS'));
    
    fid = fopen(report_filename, 'w');
    if fid == -1
        warning('Could not create report file. Analysis will only appear in console.');
        use_file = false;
    else
        use_file = true;
    end
    
    function dual_fprintf(format_str, varargin)
        % Helper function to print to both console and file
        fprintf(format_str, varargin{:});
        if use_file
            fprintf(fid, format_str, varargin{:});
        end
    end
    
    % Enhanced header for slope analysis
    dual_fprintf('===============================================\n');
    dual_fprintf('RIMLESS WHEEL - %s PARAMETER ANALYSIS REPORT\n', upper(param_name));
    dual_fprintf('===============================================\n');
    dual_fprintf('Analysis Date: %s\n', datestr(now));
    dual_fprintf('Parameter range: %.3f to %.3f rad (%.1f° to %.1f°)\n', ...
                 param_range(1), param_range(end), param_range(1)*180/pi, param_range(end)*180/pi);
    dual_fprintf('Step size: %.3f rad (%.2f°)\n', ...
                 param_range(2)-param_range(1), (param_range(2)-param_range(1))*180/pi);
    dual_fprintf('Number of simulations: %d\n', length(param_range));
    dual_fprintf('Fixed parameters:\n');
    dual_fprintf('  - Initial angular velocity: 0.95 rad/s\n');
    dual_fprintf('  - Leg length: 1.0 m\n');
    dual_fprintf('  - Half inter-leg angle (alpha): %.4f rad (%.1f°)\n', pi/8, pi/8*180/pi);
    dual_fprintf('\n');
    
    % Physical significance of slope angle
    dual_fprintf('PHYSICAL SIGNIFICANCE OF SLOPE ANGLE:\n');
    dual_fprintf('  - Positive gamma: downward slope (gravity assists motion)\n');
    dual_fprintf('  - Negative gamma: upward slope (gravity opposes motion)\n');
    dual_fprintf('  - Zero gamma: horizontal surface (original pendulum dynamics)\n');
    dual_fprintf('  - Critical angles may exist where behavior transitions occur\n\n');
    
    % Statistical summary
    stop_count = sum(strcmp(attractor_types, 'Stop'));
    cycle_count = sum(strcmp(attractor_types, 'Limit_Cycle'));
    unknown_count = sum(strcmp(attractor_types, 'Unknown'));
    total_count = length(attractor_types);
    
    dual_fprintf('BEHAVIOR DISTRIBUTION:\n');
    dual_fprintf('  - Stop behaviors: %d (%.1f%%)\n', stop_count, 100*stop_count/total_count);
    dual_fprintf('  - Limit cycle behaviors: %d (%.1f%%)\n', cycle_count, 100*cycle_count/total_count);
    dual_fprintf('  - Unknown behaviors: %d (%.1f%%)\n', unknown_count, 100*unknown_count/total_count);
    dual_fprintf('\n');
    
    if use_file
        fclose(fid);
        fprintf('\nDetailed analysis report saved to: %s\n', report_filename);
    end
end