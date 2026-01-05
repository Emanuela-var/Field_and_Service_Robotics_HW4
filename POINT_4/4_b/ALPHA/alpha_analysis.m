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
gamma = 0.08;      % slope angle (rad) - FIXED
thetadot0 = 0.95;  % initial angular velocity (rad/s) - FIXED

% Parameter to vary: half inter-leg angle (alpha)
% Range: from pi/16 to pi/4 (11.25° to 45°) - physically reasonable range
alpha_range = pi/16:pi/32:pi/4;  % From π/16 to π/4 with π/32 steps
fprintf('Analyzing half inter-leg angle parameter with %d values from %.3f to %.3f rad (%.1f° to %.1f°)\n', ...
        length(alpha_range), alpha_range(1), alpha_range(end), ...
        alpha_range(1)*180/pi, alpha_range(end)*180/pi);

% Create directory for saving plots
if ~exist('alpha_analysis_plots', 'dir')
    mkdir('alpha_analysis_plots');
end

% Storage for analysis results
results_data = [];
attractor_types = {};
simulation_results = cell(length(alpha_range), 1);

% Main parameter exploration loop
fprintf('Starting systematic exploration of alpha parameter...\n');

for idx = 1:length(alpha_range)
    alpha = alpha_range(idx);
    
    fprintf('Simulating alpha: %.4f rad (%.1f°) (%d/%d)\n', ...
            alpha, alpha*180/pi, idx, length(alpha_range));
    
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
    
    % Run simulation with current alpha value
    while t0 < tf
        options = odeset('Events', @(t, y) impact_event(t, y, alpha, gamma), 'MaxStep', dt);
        [t, y, te, ye, ie] = ode45(@(t, y) dynamics(t, y, g, l, double_support), [t0 tf], y0, options);
        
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
        step_length = NaN;
    else
        % Analyze final portion of trajectory
        final_time_threshold = max(T(end) - 5, 0.8 * T(end));
        final_time_window = T >= final_time_threshold;
        final_theta = Y(final_time_window, 1);
        final_thetadot = Y(final_time_window, 2);
        
        % Calculate final energy and step characteristics
        final_kinetic = 0.5 * l^2 * mean(final_thetadot.^2);
        final_potential = -g * l * mean(cos(final_theta));
        final_energy = final_kinetic + final_potential;
        
        % Calculate characteristic step length (important for alpha analysis)
        step_length = 2 * l * sin(alpha);  % Geometric step length
        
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
            
            % Estimate period with improved algorithm for alpha analysis
            [~, peak_indices] = findpeaks(final_thetadot, 'MinPeakDistance', 10, 'MinPeakHeight', 0.1);
            if length(peak_indices) > 2
                peak_times = T(final_time_window);
                peak_times = peak_times(peak_indices);
                period = mean(diff(peak_times));
            else
                period = NaN;
            end
        end
    end
    
    % Store results with alpha-specific metrics
    simulation_results{idx} = struct('T', T, 'Y', Y, 'alpha', alpha, ...
                                    'equilibrium_point', equilibrium_point, ...
                                    'limit_cycle_data', limit_cycle_data, ...
                                    'attractor_type', attractor_type, ...
                                    'final_energy', final_energy, ...
                                    'step_length', step_length);
    
    % Store analysis data with step length information
    results_data = [results_data; alpha, amplitude, period, final_energy, step_length];
    attractor_types{idx} = attractor_type;
    
    % Create individual simulation plot
    create_individual_plot(T, Y, alpha, attractor_type, equilibrium_point, ...
                          limit_cycle_data, period, amplitude, step_length, idx);
end

% Create comprehensive analysis plots
create_parameter_analysis_plots(alpha_range, results_data, attractor_types, 'Half Inter-leg Angle (rad)');

% Print detailed analysis summary and save to file
print_analysis_summary(alpha_range, attractor_types, results_data, 'alpha (half inter-leg angle)');

fprintf('\nAlpha parameter analysis complete!\n');
fprintf('Check the alpha_analysis_plots folder for all results.\n');
fprintf('Analysis summary saved to: alpha_analysis_plots/analysis_report.txt\n');

%% Function definitions

function dydt = dynamics(~, y, g, l, ds)
    % Dynamics function - same as original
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

function [value, isterminal, direction] = impact_event(~, y, alpha, gamma)
    % Impact event detection - variable alpha
    value = [y(1)-alpha-gamma; y(1)-gamma+alpha];
    isterminal = [1;1];
    direction = [1;-1];
end

function [yplus, ds] = impact_map(y_minus, alpha, g, l)
    % Impact map - variable alpha affects the impact conditions significantly
    if (y_minus(2) >= 0)
        theta_plus = y_minus(1) - 2*alpha;  % Key: 2*alpha jump
    else
        theta_plus = y_minus(1) + 2*alpha;  % Key: 2*alpha jump
    end
    thetadot_plus = cos(2*alpha) * y_minus(2);  % Key: cos(2*alpha) velocity reduction
    
    % Stopping condition depends on alpha through the characteristic velocity
    if (thetadot_plus < 0.01*sqrt(g/l) && thetadot_plus > -0.01*sqrt(g/l))
        thetadot_plus = 0;
        ds = 1;
    else
        ds = 0;
    end
    yplus = [theta_plus; thetadot_plus];
end

function create_individual_plot(T, Y, alpha, attractor_type, equilibrium_point, ...
                               limit_cycle_data, period, amplitude, step_length, idx)
    % Create individual plot for each simulation
    figure('Visible', 'off', 'Position', [100, 100, 1200, 500]);
    
    % Time history plot
    subplot(1, 2, 1);
    plot(T, Y(:,1), 'b', 'DisplayName', '$\theta$ (rad)', 'LineWidth', 1.5);
    hold on;
    plot(T, Y(:,2), 'r', 'DisplayName', '$\dot{\theta}$ (rad/s)', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('State');
    title(sprintf('Time History - $\\alpha$ = %.3f rad (%.1f°)', alpha, alpha*180/pi));
    legend('show');
    grid on;
    
    % Phase portrait - CLEANED VERSION WITHOUT OVERLAPPING TEXT
    subplot(1, 2, 2);
    plot(Y(:,1), Y(:,2), 'b', 'LineWidth', 1.5);
    hold on;
    plot(Y(1,1), Y(1,2), 'go', 'Marker','o','MarkerSize',8,'MarkerFaceColor','g','DisplayName','Start');
    plot(Y(end,1), Y(end,2), 'ro', 'Marker','s','MarkerSize',8,'MarkerFaceColor','r','DisplayName','End');
    
    if strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        plot(equilibrium_point(1), equilibrium_point(2), 'ko', 'Marker','*', ...
             'MarkerSize',12, 'MarkerFaceColor','k', 'MarkerEdgeColor','k', ...
             'DisplayName','Equilibrium', 'LineWidth', 2);
    end
    
    if strcmp(attractor_type, 'Limit_Cycle') && ~isempty(limit_cycle_data)
        plot(limit_cycle_data(:,1), limit_cycle_data(:,2), 'm--', 'LineWidth', 3, ...
             'DisplayName','Limit Cycle');
        plot(limit_cycle_data(1,1), limit_cycle_data(1,2), 'mo', 'Marker','diamond', ...
             'MarkerSize',8, 'MarkerFaceColor','m', 'MarkerEdgeColor','k', ...
             'DisplayName','Cycle Start');
    end
    
    xlabel('$\theta$ (rad)');
    ylabel('$\dot{\theta}$ (rad/s)');
    title(sprintf('Phase Portrait - $\\alpha$ = %.3f rad (%.1f°)', alpha, alpha*180/pi));
    legend('show', 'Location', 'best'); % Changed to 'best' for automatic positioning
    grid on;
    
    % REMOVED THE PROBLEMATIC TEXT BLOCK ENTIRELY
    % The text block that was causing the overlap has been completely removed
    % Your phase portrait will now be clearly visible without obstruction
    
    filename = sprintf('alpha_analysis_plots/simulation_%03d_alpha_%.4f.eps', idx, alpha);
    print(gcf, filename, '-depsc2');
    close(gcf);
end

function create_parameter_analysis_plots(param_range, results_data, attractor_types, param_label)
    % Create comprehensive parameter analysis plots with alpha-specific insights
    figure('Position', [100, 100, 1500, 1000]);
    
    % Plot 1: Parameter vs Attractor Type
    subplot(2, 3, 1);
    stop_indices = strcmp(attractor_types, 'Stop');
    cycle_indices = strcmp(attractor_types, 'Limit_Cycle');
    unknown_indices = strcmp(attractor_types, 'Unknown');
    
    if any(stop_indices)
        scatter(param_range(stop_indices)*180/pi, ones(sum(stop_indices), 1), 100, [1, 0, 0], 'filled', 's', 'DisplayName', 'Stop');
        hold on;
    end
    if any(cycle_indices)
        scatter(param_range(cycle_indices)*180/pi, ones(sum(cycle_indices), 1), 100, [0, 0, 1], 'filled', 's', 'DisplayName', 'Limit Cycle');
        hold on;
    end
    if any(unknown_indices)
        scatter(param_range(unknown_indices)*180/pi, ones(sum(unknown_indices), 1), 100, [0.5, 0.5, 0.5], 'filled', 's', 'DisplayName', 'Unknown');
        hold on;
    end
    
    xlabel('Half Inter-leg Angle (degrees)');
    ylabel('Attractor Type');
    title('Alpha vs Attractor Type');
    ylim([0.5, 1.5]);
    yticks([]);
    grid on;
    legend('show');
    
    % Plot 2: Alpha vs Amplitude
    subplot(2, 3, 2);
    valid_cycles = ~isnan(results_data(:, 2)) & results_data(:, 2) > 0;
    if any(valid_cycles)
        scatter(results_data(valid_cycles, 1)*180/pi, results_data(valid_cycles, 2), 50, 'filled');
        xlabel('Half Inter-leg Angle (degrees)');
        ylabel('Oscillation Amplitude (rad)');
        title('Alpha vs Amplitude');
        grid on;
    end
    
    % Plot 3: Alpha vs Period
    subplot(2, 3, 3);
    valid_periods = ~isnan(results_data(:, 3));
    if any(valid_periods)
        scatter(results_data(valid_periods, 1)*180/pi, results_data(valid_periods, 3), 50, 'filled');
        xlabel('Half Inter-leg Angle (degrees)');
        ylabel('Period (s)');
        title('Alpha vs Period');
        grid on;
    end
    
    % Plot 4: Alpha vs Step Length
    subplot(2, 3, 4);
    scatter(results_data(:, 1)*180/pi, results_data(:, 5), 50, 'filled');
    xlabel('Half Inter-leg Angle (degrees)');
    ylabel('Step Length (m)');
    title('Alpha vs Step Length');
    grid on;
    
    % Plot 5: Step Length vs Period correlation
    subplot(2, 3, 5);
    valid_both = valid_periods & ~isnan(results_data(:, 5));
    if any(valid_both)
        scatter(results_data(valid_both, 5), results_data(valid_both, 3), 50, 'filled');
        xlabel('Step Length (m)');
        ylabel('Period (s)');
        title('Step Length vs Period');
        grid on;
    end
    
    % Plot 6: Summary statistics
    subplot(2, 3, 6);
    stop_count = sum(strcmp(attractor_types, 'Stop'));
    cycle_count = sum(strcmp(attractor_types, 'Limit_Cycle'));
    unknown_count = sum(strcmp(attractor_types, 'Unknown'));
    
    bar([1, 2, 3], [stop_count, cycle_count, unknown_count]);
    xticklabels({'Stop', 'Limit Cycle', 'Unknown'});
    ylabel('Count');
    title('Attractor Distribution');
    grid on;
    
    % Add summary text with alpha-specific insights
    text(0.02, 0.98, sprintf(['Total cases: %d\\newline Stop: %d (%.1f\\%%)\\newline', ...
                             'Limit Cycles: %d (%.1f\\%%)\\newline', ...
                             'Alpha range: %.1f° to %.1f°'], ...
         length(attractor_types), stop_count, 100*stop_count/length(attractor_types), ...
         cycle_count, 100*cycle_count/length(attractor_types), ...
         param_range(1)*180/pi, param_range(end)*180/pi), ...
         'Units', 'normalized', 'VerticalAlignment', 'top', ...
         'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    
    sgtitle('Comprehensive Analysis: Half Inter-leg Angle Parameter Study');
    print(gcf, 'alpha_analysis_plots/comprehensive_analysis.eps', '-depsc2');
end

function print_analysis_summary(param_range, attractor_types, results_data, param_name)
    % Print detailed analysis summary focusing on alpha-specific effects
    
    report_filename = sprintf('alpha_analysis_plots/analysis_report_%s.txt', ...
                             datestr(now, 'yyyy-mm-dd_HH-MM-SS'));
    
    fid = fopen(report_filename, 'w');
    if fid == -1
        warning('Could not create report file. Analysis will only appear in console.');
        use_file = false;
    else
        use_file = true;
    end
    
    function dual_fprintf(format_str, varargin)
        fprintf(format_str, varargin{:});
        if use_file
            fprintf(fid, format_str, varargin{:});
        end
    end
    
    % Header with analysis metadata
    dual_fprintf('===============================================\n');
    dual_fprintf('RIMLESS WHEEL - %s PARAMETER ANALYSIS REPORT\n', upper(param_name));
    dual_fprintf('===============================================\n');
    dual_fprintf('Analysis Date: %s\n', datestr(now));
    dual_fprintf('Parameter range: %.4f to %.4f rad (%.1f° to %.1f°)\n', ...
                 param_range(1), param_range(end), param_range(1)*180/pi, param_range(end)*180/pi);
    dual_fprintf('Number of simulations: %d\n', length(param_range));
    dual_fprintf('Fixed parameters:\n');
    dual_fprintf('  - Leg length: 1.0 m\n');
    dual_fprintf('  - Initial angular velocity: 0.95 rad/s\n');
    dual_fprintf('  - Slope angle (gamma): %.4f rad (%.1f°)\n', 0.08, 0.08*180/pi);
    dual_fprintf('\n');
    
    % Physical significance of alpha
    dual_fprintf('PHYSICAL SIGNIFICANCE OF ALPHA:\n');
    dual_fprintf('  Alpha represents half the angle between adjacent legs of the rimless wheel.\n');
    dual_fprintf('  Key effects:\n');
    dual_fprintf('    - Controls step length: step = 2*l*sin(alpha)\n');
    dual_fprintf('    - Affects impact conditions through theta jumps of 2*alpha\n');
    dual_fprintf('    - Influences velocity reduction factor: cos(2*alpha)\n');
    dual_fprintf('    - Determines impact frequency and energy dissipation\n');
    dual_fprintf('\n');
    
    % Detailed simulation results
    dual_fprintf('DETAILED SIMULATION RESULTS:\n');
    dual_fprintf('%-6s %-12s %-10s %-12s %-12s %-12s %-15s\n', ...
                'Index', 'Alpha(rad)', 'Alpha(°)', 'Attractor', 'Amplitude', 'Period', 'Step Length');
    dual_fprintf('%-6s %-12s %-10s %-12s %-12s %-12s %-15s\n', ...
                '-----', '--------', '-------', '---------', '---------', '------', '-----------');
    
    for i = 1:length(param_range)
        amplitude_str = sprintf('%.4f', results_data(i, 2));
        if isnan(results_data(i, 2)) || results_data(i, 2) == 0
            amplitude_str = 'N/A';
        end
        
        period_str = sprintf('%.4f', results_data(i, 3));
        if isnan(results_data(i, 3))
            period_str = 'N/A';
        end
        
        dual_fprintf('%-6d %-12.4f %-10.1f %-12s %-12s %-12s %-15.4f\n', ...
                    i, param_range(i), param_range(i)*180/pi, attractor_types{i}, ...
                    amplitude_str, period_str, results_data(i, 5));
    end
    dual_fprintf('\n');
    
    % Alpha-specific theoretical analysis
    dual_fprintf('THEORETICAL PREDICTIONS FOR ALPHA VARIATION:\n');
    dual_fprintf('  Expected behaviors:\n');
    dual_fprintf('    - Small alpha: Frequent impacts, high energy dissipation\n');
    dual_fprintf('    - Large alpha: Less frequent impacts, lower energy dissipation\n');
    dual_fprintf('    - Impact velocity scaling: v_after = cos(2*alpha) * v_before\n');
    dual_fprintf('    - Critical alpha values may exist where behavior transitions occur\n');
    dual_fprintf('\n');
    
    % Impact analysis
    dual_fprintf('IMPACT CHARACTERISTICS ANALYSIS:\n');
    for i = 1:length(param_range)
        velocity_reduction = cos(2*param_range(i));
        dual_fprintf('  Alpha = %.3f rad (%.1f°): Velocity reduction factor = %.3f\n', ...
                    param_range(i), param_range(i)*180/pi, velocity_reduction);
    end
    dual_fprintf('\n');
    
    % Statistical summary
    stop_indices = strcmp(attractor_types, 'Stop');
    cycle_indices = strcmp(attractor_types, 'Limit_Cycle');
    unknown_indices = strcmp(attractor_types, 'Unknown');
    
    dual_fprintf('STATISTICAL SUMMARY:\n');
    dual_fprintf('  Stopping cases: %d (%.1f%% of total)\n', ...
                sum(stop_indices), 100*sum(stop_indices)/length(attractor_types));
    dual_fprintf('  Limit cycle cases: %d (%.1f%% of total)\n', ...
                sum(cycle_indices), 100*sum(cycle_indices)/length(attractor_types));
    dual_fprintf('  Unknown cases: %d (%.1f%% of total)\n', ...
                sum(unknown_indices), 100*sum(unknown_indices)/length(attractor_types));
    dual_fprintf('\n');
    
    dual_fprintf('===============================================\n');
    dual_fprintf('END OF ALPHA ANALYSIS REPORT\n');
    dual_fprintf('===============================================\n');
    
    if use_file
        fclose(fid);
        fprintf('\nDetailed analysis report saved to: %s\n', report_filename);
    end
end