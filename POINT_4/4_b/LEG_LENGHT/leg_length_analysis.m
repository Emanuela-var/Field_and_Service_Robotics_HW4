clc
close all
clear all

% Set LaTeX interpreter as default
set(0,'DefaultTextInterpreter','latex');
set(0,'DefaultAxesTickLabelInterpreter','latex');
set(0,'DefaultLegendInterpreter','latex');

% Fixed parameters (from original simulation)
g = 9.81;          % gravity (m/s^2)
alpha = pi/8;      % half inter-leg angle (rad) - FIXED
gamma = 0.08;      % slope angle (rad) - FIXED
thetadot0 = 0.95;  % initial angular velocity (rad/s) - FIXED

% Parameter to vary: leg length
l_range = 0.5:0.1:2.0;  % From 0.5 to 2.0 meters with 0.1 steps
fprintf('Analyzing leg length parameter with %d values from %.1f to %.1f meters\n', ...
        length(l_range), l_range(1), l_range(end));

% Create directory for saving plots
if ~exist('leg_length_analysis_plots', 'dir')
    mkdir('leg_length_analysis_plots');
end

% Storage for analysis results
results_data = [];
attractor_types = {};
simulation_results = cell(length(l_range), 1);

% Main parameter exploration loop
fprintf('Starting systematic exploration of leg length parameter...\n');

for idx = 1:length(l_range)
    l = l_range(idx);
    
    fprintf('Simulating leg length: %.1f m (%d/%d)\n', l, idx, length(l_range));
    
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
    
    % Run simulation with current leg length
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
    else
        % Analyze final portion of trajectory
        final_time_threshold = max(T(end) - 5, 0.8 * T(end));
        final_time_window = T >= final_time_threshold;
        final_theta = Y(final_time_window, 1);
        final_thetadot = Y(final_time_window, 2);
        
        % Calculate final energy (important for understanding parameter effects)
        final_kinetic = 0.5 * l^2 * mean(final_thetadot.^2);
        final_potential = -g * l * mean(cos(final_theta));
        final_energy = final_kinetic + final_potential;
        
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
    simulation_results{idx} = struct('T', T, 'Y', Y, 'l', l, ...
                                    'equilibrium_point', equilibrium_point, ...
                                    'limit_cycle_data', limit_cycle_data, ...
                                    'attractor_type', attractor_type, ...
                                    'final_energy', final_energy);
    
    % Store analysis data with additional energy information
    results_data = [results_data; l, amplitude, period, final_energy];
    attractor_types{idx} = attractor_type;
    
    % Create individual simulation plot
    create_individual_plot(T, Y, l, attractor_type, equilibrium_point, ...
                          limit_cycle_data, period, amplitude, idx);
end

% Create comprehensive analysis plots
create_parameter_analysis_plots(l_range, results_data, attractor_types, 'Leg Length (m)');

% Print detailed analysis summary and save to file
print_analysis_summary(l_range, attractor_types, results_data, 'leg length');

fprintf('\nLeg length parameter analysis complete!\n');
fprintf('Check the leg_length_analysis_plots folder for all results.\n');
fprintf('Analysis summary saved to: leg_length_analysis_plots/analysis_report.txt\n');

%% Function definitions

function dydt = dynamics(~, y, g, l, ds)
    % Dynamics function - same as original but with variable l
    theta = y(1);
    thetadot = y(2);
    if (~ds)
        dtheta = thetadot;
        dthetadot = (g/l) * sin(theta);  % Note: g/l dependency
    else
        dtheta = 0;
        dthetadot = 0;
    end
    dydt = [dtheta; dthetadot];
end

function [value, isterminal, direction] = impact_event(~, y, alpha, gamma)
    % Impact event detection - same as original
    value = [y(1)-alpha-gamma; y(1)-gamma+alpha];
    isterminal = [1;1];
    direction = [1;-1];
end

function [yplus, ds] = impact_map(y_minus, alpha, g, l)
    % Impact map - same as original but with variable l
    if (y_minus(2) >= 0)
        theta_plus = y_minus(1) - 2*alpha;
    else
        theta_plus = y_minus(1) + 2*alpha;
    end
    thetadot_plus = cos(2*alpha) * y_minus(2);
    if (thetadot_plus < 0.01*sqrt(g/l) && thetadot_plus > -0.01*sqrt(g/l))
        thetadot_plus = 0;
        ds = 1;
    else
        ds = 0;
    end
    yplus = [theta_plus; thetadot_plus];
end

function create_individual_plot(T, Y, l, attractor_type, equilibrium_point, ...
                               limit_cycle_data, period, amplitude, idx)
    % Create individual plot for each simulation
    figure('Visible', 'off', 'Position', [100, 100, 1200, 500]);
    
    % Time history plot
    subplot(1, 2, 1);
    plot(T, Y(:,1), 'b', 'DisplayName', '$\theta$ (rad)', 'LineWidth', 1.5);
    hold on;
    plot(T, Y(:,2), 'r', 'DisplayName', '$\dot{\theta}$ (rad/s)', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('State');
    title(sprintf('Time History - Leg Length $l$ = %.1f m', l));
    legend('show');
    grid on;
    
    % Phase portrait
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
    title('Phase Portrait');
    legend('show', 'Location', 'southwest');
    grid on;
    
    % Add parameter-specific information
    if strcmp(attractor_type, 'Limit_Cycle') && ~isnan(period)
        text(0.02, 0.98, sprintf('Period: %.2f s\nAmplitude: %.3f rad\nLeg Length: %.1f m', ...
             period, amplitude, l), 'Units', 'normalized', 'VerticalAlignment', 'top', ...
             'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    elseif strcmp(attractor_type, 'Stop') && ~isempty(equilibrium_point)
        text(0.02, 0.98, sprintf('Equilibrium: (%.3f, %.3f)\nLeg Length: %.1f m', ...
             equilibrium_point(1), equilibrium_point(2), l), 'Units', 'normalized', ...
             'VerticalAlignment', 'top', 'BackgroundColor', 'white', 'EdgeColor', 'black', ...
             'Interpreter', 'latex');
    end
    
    filename = sprintf('leg_length_analysis_plots/simulation_%03d_l_%.1f.eps', idx, l);
    print(gcf, filename, '-depsc2');
    close(gcf);
end

function create_parameter_analysis_plots(param_range, results_data, attractor_types, param_label)
    % Create comprehensive parameter analysis plots
    figure('Position', [100, 100, 1400, 1000]);
    
    % Plot 1: Parameter vs Attractor Type
    subplot(2, 3, 1);
    stop_indices = strcmp(attractor_types, 'Stop');
    cycle_indices = strcmp(attractor_types, 'Limit_Cycle');
    unknown_indices = strcmp(attractor_types, 'Unknown');
    
    if any(stop_indices)
        scatter(param_range(stop_indices), ones(sum(stop_indices), 1), 100, [1, 0, 0], 'filled', 's', 'DisplayName', 'Stop');
        hold on;
    end
    if any(cycle_indices)
        scatter(param_range(cycle_indices), ones(sum(cycle_indices), 1), 100, [0, 0, 1], 'filled', 's', 'DisplayName', 'Limit Cycle');
        hold on;
    end
    if any(unknown_indices)
        scatter(param_range(unknown_indices), ones(sum(unknown_indices), 1), 100, [0.5, 0.5, 0.5], 'filled', 's', 'DisplayName', 'Unknown');
        hold on;
    end
    
    xlabel(param_label);
    ylabel('Attractor Type');
    title('Parameter vs Attractor Type');
    ylim([0.5, 1.5]);
    yticks([]);
    grid on;
    legend('show');
    
    % Plot 2: Parameter vs Amplitude
    subplot(2, 3, 2);
    valid_cycles = ~isnan(results_data(:, 2)) & results_data(:, 2) > 0;
    if any(valid_cycles)
        scatter(results_data(valid_cycles, 1), results_data(valid_cycles, 2), 50, 'filled');
        xlabel(param_label);
        ylabel('Oscillation Amplitude (rad)');
        title('Parameter vs Amplitude');
        grid on;
    end
    
    % Plot 3: Parameter vs Period
    subplot(2, 3, 3);
    valid_periods = ~isnan(results_data(:, 3));
    if any(valid_periods)
        scatter(results_data(valid_periods, 1), results_data(valid_periods, 3), 50, 'filled');
        xlabel(param_label);
        ylabel('Period (s)');
        title('Parameter vs Period');
        grid on;
    end
    
    % Plot 4: Parameter vs Final Energy
    subplot(2, 3, 4);
    valid_energy = ~isnan(results_data(:, 4));
    if any(valid_energy)
        scatter(results_data(valid_energy, 1), results_data(valid_energy, 4), 50, 'filled');
        xlabel(param_label);
        ylabel('Final Energy (J)');
        title('Parameter vs Final Energy');
        grid on;
    end
    
    % Plot 5: Energy vs Amplitude correlation
    subplot(2, 3, 5);
    valid_both = valid_cycles & valid_energy;
    if any(valid_both)
        scatter(results_data(valid_both, 4), results_data(valid_both, 2), 50, 'filled');
        xlabel('Final Energy (J)');
        ylabel('Amplitude (rad)');
        title('Energy vs Amplitude');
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
    
    % Add summary text with physical insights
    text(0.02, 0.98, sprintf(['Total cases: %d\nStop: %d (%.1f\\%%)\n', ...
                             'Limit Cycles: %d (%.1f\\%%)'], ...
         length(attractor_types), stop_count, 100*stop_count/length(attractor_types), ...
         cycle_count, 100*cycle_count/length(attractor_types)), ...
         'Units', 'normalized', 'VerticalAlignment', 'top', ...
         'BackgroundColor', 'white', 'EdgeColor', 'black', 'Interpreter', 'latex');
    
    sgtitle(sprintf('Comprehensive Analysis: %s Parameter Study', param_label));
    print(gcf, 'leg_length_analysis_plots/comprehensive_analysis.eps', '-depsc2');
end

function print_analysis_summary(param_range, attractor_types, results_data, param_name)
    % Print detailed analysis summary to console AND save to file
    
    % Create filename with timestamp for unique identification
    report_filename = sprintf('leg_length_analysis_plots/analysis_report_%s.txt', ...
                             datestr(now, 'yyyy-mm-dd_HH-MM-SS'));
    
    % Open file for writing
    fid = fopen(report_filename, 'w');
    if fid == -1
        warning('Could not create report file. Analysis will only appear in console.');
        use_file = false;
    else
        use_file = true;
    end
    
    % Function to write to both console and file
    function dual_fprintf(format_str, varargin)
        fprintf(format_str, varargin{:}); % Print to console
        if use_file
            fprintf(fid, format_str, varargin{:}); % Print to file
        end
    end
    
    % Header with analysis metadata
    dual_fprintf('===============================================\n');
    dual_fprintf('RIMLESS WHEEL - %s PARAMETER ANALYSIS REPORT\n', upper(param_name));
    dual_fprintf('===============================================\n');
    dual_fprintf('Analysis Date: %s\n', datestr(now));
    dual_fprintf('Parameter range: %.2f to %.2f (step: %.2f)\n', ...
                 param_range(1), param_range(end), param_range(2)-param_range(1));
    dual_fprintf('Number of simulations: %d\n', length(param_range));
    dual_fprintf('Fixed parameters:\n');
    dual_fprintf('  - Initial angular velocity: 0.95 rad/s\n');
    dual_fprintf('  - Half inter-leg angle (alpha): %.4f rad (%.1f°)\n', pi/8, pi/8*180/pi);
    dual_fprintf('  - Slope angle (gamma): %.4f rad (%.1f°)\n', 0.08, 0.08*180/pi);
    dual_fprintf('\n');
    
    % Detailed simulation results
    dual_fprintf('DETAILED SIMULATION RESULTS:\n');
    dual_fprintf('%-10s %-15s %-12s %-12s %-15s\n', 'Index', param_name, 'Attractor', 'Amplitude', 'Period');
    dual_fprintf('%-10s %-15s %-12s %-12s %-15s\n', '-----', '--------', '---------', '---------', '------');
    
    for i = 1:length(param_range)
        amplitude_str = sprintf('%.4f', results_data(i, 2));
        if isnan(results_data(i, 2)) || results_data(i, 2) == 0
            amplitude_str = 'N/A';
        end
        
        period_str = sprintf('%.4f', results_data(i, 3));
        if isnan(results_data(i, 3))
            period_str = 'N/A';
        end
        
        dual_fprintf('%-10d %-15.2f %-12s %-12s %-15s\n', ...
                    i, param_range(i), attractor_types{i}, amplitude_str, period_str);
    end
    dual_fprintf('\n');
    
    % Transition analysis
    dual_fprintf('TRANSITION ANALYSIS:\n');
    current_type = attractor_types{1};
    transition_points = [];
    transition_count = 0;
    
    for i = 2:length(attractor_types)
        if ~strcmp(attractor_types{i}, current_type)
            transition_count = transition_count + 1;
            dual_fprintf('  Transition %d: At %s = %.2f, %s -> %s\n', ...
                        transition_count, param_name, param_range(i), current_type, attractor_types{i});
            transition_points = [transition_points, param_range(i)];
            current_type = attractor_types{i};
        end
    end
    
    if isempty(transition_points)
        dual_fprintf('  No transitions detected - consistent behavior across parameter range\n');
        dual_fprintf('  Dominant behavior: %s\n', attractor_types{1});
    else
        dual_fprintf('  Total transitions: %d\n', transition_count);
    end
    dual_fprintf('\n');
    
    % Statistical summary with enhanced analysis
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
    
    % Detailed analysis for limit cycles
    if any(cycle_indices)
        cycle_params = param_range(cycle_indices);
        cycle_amplitudes = results_data(cycle_indices, 2);
        cycle_periods = results_data(cycle_indices, 3);
        cycle_energies = results_data(cycle_indices, 4);
        valid_periods = ~isnan(cycle_periods);
        valid_energies = ~isnan(cycle_energies);
        
        dual_fprintf('LIMIT CYCLE CHARACTERISTICS:\n');
        dual_fprintf('  Parameter range for cycles: %.2f to %.2f\n', ...
                    min(cycle_params), max(cycle_params));
        dual_fprintf('  Amplitude statistics:\n');
        dual_fprintf('    Mean: %.4f ± %.4f rad\n', mean(cycle_amplitudes), std(cycle_amplitudes));
        dual_fprintf('    Range: %.4f to %.4f rad\n', min(cycle_amplitudes), max(cycle_amplitudes));
        
        if any(valid_periods)
            dual_fprintf('  Period statistics:\n');
            dual_fprintf('    Mean: %.4f ± %.4f s\n', ...
                        mean(cycle_periods(valid_periods)), std(cycle_periods(valid_periods)));
            dual_fprintf('    Range: %.4f to %.4f s\n', ...
                        min(cycle_periods(valid_periods)), max(cycle_periods(valid_periods)));
        end
        
        if any(valid_energies)
            dual_fprintf('  Energy statistics:\n');
            dual_fprintf('    Mean final energy: %.4f ± %.4f J\n', ...
                        mean(cycle_energies(valid_energies)), std(cycle_energies(valid_energies)));
            dual_fprintf('    Energy range: %.4f to %.4f J\n', ...
                        min(cycle_energies(valid_energies)), max(cycle_energies(valid_energies)));
        end
        dual_fprintf('\n');
    end
    
    % Physical insights and theoretical predictions
    dual_fprintf('PHYSICAL INSIGHTS AND THEORETICAL ANALYSIS:\n');
    if strcmp(param_name, 'leg length')
        dual_fprintf('  Theoretical expectations for leg length variation:\n');
        dual_fprintf('    - Natural frequency scaling: ω₀ ∝ √(g/l)\n');
        dual_fprintf('    - Inertia scaling: I ∝ ml²\n');
        dual_fprintf('    - Energy scaling affects stability boundaries\n');
        dual_fprintf('    - Longer legs should produce slower oscillations\n');
        dual_fprintf('    - Impact velocity threshold scales as √(g/l)\n');
        dual_fprintf('\n');
        
        % Analyze if theoretical predictions are confirmed
        if any(cycle_indices) && sum(valid_periods) > 2
            cycle_l_values = param_range(cycle_indices);
            valid_idx = cycle_indices & ~isnan(results_data(:,3))';
            if sum(valid_idx) > 2
                l_for_periods = param_range(valid_idx);
                periods_for_analysis = results_data(valid_idx, 3);
                
                % Check if period scales roughly as sqrt(l)
                theoretical_scaling = sqrt(l_for_periods / l_for_periods(1));
                observed_scaling = periods_for_analysis / periods_for_analysis(1);
                correlation_coeff = corrcoef(theoretical_scaling, observed_scaling);
                
                dual_fprintf('  Theoretical validation:\n');
                dual_fprintf('    Period-length correlation coefficient: %.3f\n', correlation_coeff(1,2));
                if abs(correlation_coeff(1,2)) > 0.7
                    dual_fprintf('    Strong correlation confirms √(l) scaling prediction\n');
                elseif abs(correlation_coeff(1,2)) > 0.4
                    dual_fprintf('    Moderate correlation partially supports theoretical prediction\n');
                else
                    dual_fprintf('    Weak correlation suggests nonlinear effects dominate\n');
                end
            end
        end
    end
    

    
    
    dual_fprintf('\n');
    dual_fprintf('===============================================\n');
    dual_fprintf('END OF ANALYSIS REPORT\n');
    dual_fprintf('===============================================\n');
    
    % Close file if it was opened successfully
    if use_file
        fclose(fid);
        fprintf('\nDetailed analysis report saved to: %s\n', report_filename);
    end
end