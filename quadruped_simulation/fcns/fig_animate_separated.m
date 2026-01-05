function [t,EA,EAd] = fig_animate_separated(tout,Xout,Uout,Xdout,Udout,Uext,p)

flag_movie = p.flag_movie;

% Setup video writer for animation only
if flag_movie
    try
        name = ['robot_animation.mp4'];
        vidfile = VideoWriter(name,'MPEG-4');
        vidfile.FrameRate = 30; % Set frame rate for smoother video
    catch ME
        name = ['robot_animation'];
        vidfile = VideoWriter(name,'Motion JPEG AVI');
    end
    open(vidfile);
end

%% Smoothen data for animation
t = (tout(1):p.simTimeStep:tout(end));
X = interp1(tout,Xout,t);
U = interp1(tout,Uout,t);
Xd = interp1(tout,Xdout,t);
Ud = interp1(tout,Udout,t);
Ue = interp1(tout,Uext,t);

%% Pre-calculate Euler angles for efficiency
nt = length(t);
EA = zeros(nt,3);
EAd = zeros(nt,3);
for ii = 1:nt
    EA(ii,:) = fcn_X2EA(X(ii,:));
    EAd(ii,:) = fcn_X2EA(Xd(ii,:));
end

% Prepare ZOH force data for plotting
t2 = repelem(t,2);
t2(1) = []; t2(end+1) = t2(end);
U2 = repelem(U,2,1);

%% Create separate figures
% Figure 1: 3D Robot Animation (for video recording)
fig_animation = figure('Name', '3D Robot Animation', 'Position', [100 100 800 600]);
set(fig_animation, 'Color', 'white');
set(0, 'DefaultFigureRenderer', 'opengl');

% Figure 2: Data Plots with improved formatting
fig_plots = figure('Name', 'Robot State and Control Data', 'Position', [950 100 1000 800]);
set(fig_plots, 'Color', 'white');

% Create subplots for data visualization
subplot_positions = [
    0.05, 0.70, 0.45, 0.24;  % Position plot (top left)
    0.05, 0.38, 0.45, 0.24;  % Velocity plot (middle left)
    0.05, 0.06, 0.45, 0.24;  % Angular velocity plot (bottom left)
    0.545, 0.70, 0.45, 0.24;  % Control forces plot Legs 1&2 (top right)
    0.545, 0.38, 0.45, 0.24;   % Control forces plot Legs 3&4 (bottom right)
    0.545, 0.06, 0.40, 0.24;
];


% Initialize subplot handles
h_pos = subplot('Position', subplot_positions(1,:));
h_vel = subplot('Position', subplot_positions(2,:));
h_omega = subplot('Position', subplot_positions(3,:));
h_force12 = subplot('Position', subplot_positions(4,:));
h_force34 = subplot('Position', subplot_positions(5,:));
h_summary = subplot('Position', subplot_positions(6,:));

% Set up plot properties
plot_props = struct();
plot_props.LineWidth = 2;
plot_props.FontSize = 10;
plot_props.FontWeight = 'bold';

% Define dark yellow color
dark_yellow = [0.8 0.6 0]; % RGB for dark yellow

%% Animation loop
fprintf('Starting animation with %d frames...\n', nt);
waitbar_h = waitbar(0, 'Generating animation...');

for ii = 1:p.playSpeed:nt
    %% 3D Animation (Figure 1)
    figure(fig_animation);
    clf; % Clear the animation figure
    
    % Get robot center of mass position for camera positioning
    pcom = X(ii,1:3)';
    
    % Set up 3D plot
    hold on; grid on; axis equal;
    xlim([pcom(1)-0.8 pcom(1)+0.8]);
    ylim([pcom(2)-0.8 pcom(2)+0.8]);
    zlim([-0.2 0.8]);
    
    % Set viewing angle for better visualization
    view([30, 25]); % Adjusted for better perspective
    
    % Plot actual robot
    fig_plot_robot(X(ii,:)', U(ii,:)', Ue(ii,:)', p);
    
    % Plot desired robot (semi-transparent)
    fig_plot_robot_d(Xd(ii,:)', 0*Ud(ii,:)', p);
    
    % Add informative text labels
    text(pcom(1)-0.3, pcom(2)+0.4, 0.6, sprintf('Time: %.2f s', t(ii)), ...
         'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'white');
    text(pcom(1)-0.3, pcom(2)+0.4, 0.5, sprintf('Desired Vel: %.2f m/s', Xd(ii,4)), ...
         'FontSize', 10, 'Color', 'blue', 'BackgroundColor', 'white');
    text(pcom(1)-0.3, pcom(2)+0.4, 0.4, sprintf('Actual Vel: %.2f m/s', X(ii,4)), ...
         'FontSize', 10, 'Color', 'red', 'BackgroundColor', 'white');
    
    % Add title
    title('Quadruped Robot Dynamics Simulation', 'FontSize', 14, 'FontWeight', 'bold');
    xlabel('X [m]', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Y [m]', 'FontSize', 12, 'FontWeight', 'bold');
    zlabel('Z [m]', 'FontSize', 12);
    
    %% Data Plots (Figure 2)
    figure(fig_plots);
    
    % Position plot
    plot(h_pos, t(1:ii), X(1:ii,1), 'r-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'X (actual)');
    hold(h_pos, 'on');
    plot(h_pos, t(1:ii), X(1:ii,2), 'g-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'Y (actual)');
    plot(h_pos, t(1:ii), X(1:ii,3), 'b-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'Z (actual)');
    plot(h_pos, t(1:ii), Xd(1:ii,1), 'r--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'X (desired)');
    plot(h_pos, t(1:ii), Xd(1:ii,2), 'g--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'Y (desired)');
    plot(h_pos, t(1:ii), Xd(1:ii,3), 'b--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'Z (desired)');
    xlim(h_pos, [t(1) t(end)]);
    title(h_pos, 'Position Tracking', 'FontSize', plot_props.FontSize, 'FontWeight', plot_props.FontWeight);
    xlabel(h_pos, 'Time [s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    ylabel(h_pos, 'Position [m]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    legend(h_pos, 'Location', 'eastoutside', 'FontSize', 8);
    grid(h_pos, 'on');
    hold(h_pos, 'off');
    
    % Velocity plot
    plot(h_vel, t(1:ii), X(1:ii,4), 'r-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vX (actual)');
    hold(h_vel, 'on');
    plot(h_vel, t(1:ii), X(1:ii,5), 'g-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vY (actual)');
    plot(h_vel, t(1:ii), X(1:ii,6), 'b-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vZ (actual)');
    plot(h_vel, t(1:ii), Xd(1:ii,4), 'r--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vX (desired)');
    plot(h_vel, t(1:ii), Xd(1:ii,5), 'g--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vY (desired)');
    plot(h_vel, t(1:ii), Xd(1:ii,6), 'b--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'vZ (desired)');
    xlim(h_vel, [t(1) t(end)]);
    title(h_vel, 'Velocity Tracking', 'FontSize', plot_props.FontSize, 'FontWeight', plot_props.FontWeight);
    xlabel(h_vel, 'Time [s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    ylabel(h_vel, 'Velocity [m/s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    legend(h_vel, 'Location', 'eastoutside', 'FontSize', 8);
    grid(h_vel, 'on');
    hold(h_vel, 'off');
    
    % Angular velocity plot
    plot(h_omega, t(1:ii), X(1:ii,16), 'r-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωX (actual)');
    hold(h_omega, 'on');
    plot(h_omega, t(1:ii), X(1:ii,17), 'g-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωY (actual)');
    plot(h_omega, t(1:ii), X(1:ii,18), 'b-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωZ (actual)');
    plot(h_omega, t(1:ii), Xd(1:ii,16), 'r--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωX (desired)');
    plot(h_omega, t(1:ii), Xd(1:ii,17), 'g--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωY (desired)');
    plot(h_omega, t(1:ii), Xd(1:ii,18), 'b--', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'ωZ (desired)');
    xlim(h_omega, [t(1) t(end)]);
    title(h_omega, 'Angular Velocity', 'FontSize', plot_props.FontSize, 'FontWeight', plot_props.FontWeight);
    xlabel(h_omega, 'Time [s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    ylabel(h_omega, '\omega [rad/s]', 'FontSize', plot_props.FontSize, 'Interpreter', 'tex', 'FontWeight', 'bold');
    legend(h_omega, 'Location', 'eastoutside', 'FontSize', 8);
    grid(h_omega, 'on');
    hold(h_omega, 'off');
    
    plot(h_force12, t2(1:2*ii), U2(1:2*ii,3), 'r-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'L1');
    hold(h_force12, 'on');
    plot(h_force12, t2(1:2*ii), U2(1:2*ii,6), 'b-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'L2');
    plot(h_force12, t(1:ii), Ud(1:ii,3), 'r--', 'LineWidth', 1.5, 'DisplayName', 'L1 (desired)');
    plot(h_force12, t(1:ii), Ud(1:ii,6), 'b--', 'LineWidth', 1.5, 'DisplayName', 'L2 (desired)');
    xlim(h_force12, [t(1) t(end)]);
    ylim(h_force12, [-5 189]);
    title(h_force12, 'Ground Reaction Forces - Legs 1&2', 'FontSize', plot_props.FontSize, 'FontWeight', plot_props.FontWeight);
    xlabel(h_force12, 'Time [s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    ylabel(h_force12, 'Force [N]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    legend(h_force12, 'Location', 'eastoutside', 'FontSize', 9);
    grid(h_force12, 'on');
    hold(h_force12, 'off');
    
    % Control forces plot Legs 3&4 (bottom right)
    plot(h_force34, t2(1:2*ii), U2(1:2*ii,9), 'g-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'L3');
    hold(h_force34, 'on');
    plot(h_force34, t2(1:2*ii), U2(1:2*ii,12), 'k-', 'LineWidth', plot_props.LineWidth, 'DisplayName', 'L4');
    plot(h_force34, t(1:ii), Ud(1:ii,9), 'g--', 'LineWidth', 1.5, 'DisplayName', 'L3 (desired)');
    plot(h_force34, t(1:ii), Ud(1:ii,12), 'k--', 'LineWidth', 1.5, 'DisplayName', 'L4 (desired)');
    xlim(h_force34, [t(1) t(end)]);
    ylim(h_force34, [-5 180]);
    title(h_force34, 'Ground Reaction Forces - Legs 3&4', 'FontSize', plot_props.FontSize, 'FontWeight', plot_props.FontWeight);
    xlabel(h_force34, 'Time [s]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    ylabel(h_force34, 'Force [N]', 'FontSize', plot_props.FontSize, 'FontWeight', 'bold');
    legend(h_force34, 'Location', 'eastoutside', 'FontSize', 9);
    grid(h_force34, 'on');
    hold(h_force34, 'off');

    figure(fig_plots);  % Assicurati di essere nella figura dei dati
    
    % Seleziona il subplot della tabella
    axes(h_summary);
    cla; % Pulisci il subplot precedente
    
    % Calcola i dati per la tabella
    current_time = t(ii);
    
    % Calcola distanza percorsa
    if ii > 1
        dx = diff(X(1:ii,1));
        dy = diff(X(1:ii,2));
        dz = diff(X(1:ii,3));
        distances = sqrt(dx.^2 + dy.^2 + dz.^2);
        total_distance = sum(distances);
    else
        total_distance = 0;
    end
    
    % Calcola velocità media
    if current_time > 0
        avg_velocity = total_distance / current_time;
    else
        avg_velocity = 0;
    end
    
    % Posizione finale corrente
    final_pos = X(ii,1:3);
    
    % Velocità finale corrente
    final_vel = X(ii,4:6);
    final_vel_magnitude = norm(final_vel);
    
    % Rimuovi assi e ticks
    axis off;
    
    % Crea il testo della tabella
    table_text = {
        'SIMULATION SUMMARY';
        '';
        sprintf('Simulation time: %.2f s', current_time);
        sprintf('Distance traveled: %.2f m', total_distance);
        sprintf('Average velocity: %.2f m/s', avg_velocity);
        sprintf('Current speed: %.2f m/s', final_vel_magnitude);
        '';
        'CURRENT POSITION:';
        sprintf('  X: %.3f m', final_pos(1));
        sprintf('  Y: %.3f m', final_pos(2));
        sprintf('  Z: %.3f m', final_pos(3));
        '';
        'CURRENT VELOCITY:';
        sprintf('  vX: %.3f m/s', final_vel(1));
        sprintf('  vY: %.3f m/s', final_vel(2));
        sprintf('  vZ: %.3f m/s', final_vel(3));
    };
    
    % Posiziona il testo
    y_positions = linspace(0.95, 0.05, length(table_text));
    
    for jj = 1:length(table_text)
        if jj == 1  % Titolo
            text(0.5, y_positions(jj), table_text{jj}, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', 12, 'FontWeight', 'bold', 'Color', 'blue');
        elseif contains(table_text{jj}, 'POSITION:') || contains(table_text{jj}, 'VELOCITY:')  % Sottotitoli
            text(0.05, y_positions(jj), table_text{jj}, ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
                'FontSize', 10, 'FontWeight', 'bold', 'Color', 'red');
        elseif ~isempty(table_text{jj})  % Dati normali
            text(0.05, y_positions(jj), table_text{jj}, ...
                'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
                'FontSize', 9, 'FontWeight', 'bold', 'Color', 'black');
        end
    end
    
    % Aggiungi un riquadro attorno alla tabella
    rectangle('Position', [0.02, 0.02, 0.96, 0.96], 'EdgeColor', 'black', 'LineWidth', 1.5);
    
    % Imposta i limiti
    xlim([0 1]);
    ylim([0 1]);
    

    %% Record animation frame (only from the 3D animation figure)
    if flag_movie
        figure(fig_animation); % Make sure we're capturing the animation figure
        writeVideo(vidfile, getframe(fig_animation));
    end
    
    % Update progress
    if mod(ii, 50) == 0 || ii == nt
        waitbar(ii/nt, waitbar_h, sprintf('Frame %d/%d', ii, nt));
    end
    
    % Pause for real-time visualization (optional)
    pause(0.01);
end

close(waitbar_h);

%% Close video file
if flag_movie
    close(vidfile);
    fprintf('Animation saved as: %s\n', name);
end

%% Save the final plots as EPS vector format
figure(fig_plots);
print(fig_plots, 'robot_data_plots', '-depsc', '-r300'); % High resolution EPS
fprintf('Data plots saved as: robot_data_plots.eps\n');
fprintf('Animation and plotting complete!\n');

end