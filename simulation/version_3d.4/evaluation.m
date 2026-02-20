%% RIS-aided FMCW Radar - Unified SNR & Clutter Benchmark
num_trials = 100;
threshold_small = 0.5;  % 50 cm detection threshold
threshold_large = 2.0;  % 2 m detection threshold
save_results = true;

%% Define radar positions to test
radar_positions = [
    0,   0.1, 1.5;   % Position 1: current
    3,   0,   1.5;   % Position 2
    -2,  4,   3;     % Position 3
    0,   5,   1.5;    % Position 4
    -5,   0,   0     % Position 5
];

num_positions = size(radar_positions, 1);

%% Unified Benchmark: SNR × Clutter Sweep × Positions

zeta_values_dB = [0, 25, 30, 35, 40, 45];
clutter_counts = [0, 5, 10];  % No clutter, Moderate, Heavy
clutter_names = {'No Clutter', 'Moderate', 'Heavy'};

num_snr = length(zeta_values_dB);
num_clutter = length(clutter_counts);

%% Loop over each radar position
for pos_idx = 1:num_positions
    
    current_pos = radar_positions(pos_idx, :)';  % Column vector [x; y; z]
    
    fprintf('\n\n========================================\n');
    fprintf('TESTING RADAR POSITION %d: [%.2f, %.2f, %.2f]\n', ...
        pos_idx, current_pos(1), current_pos(2), current_pos(3));
    fprintf('========================================\n');
    
    % Create results folder for this position
    results_folder = sprintf( ...
        '1K_100t_evarilos_results_TRX_x%.2f_y%.2f_z%.2f', ...
        current_pos(1), current_pos(2), current_pos(3));
    
    if save_results && ~exist(results_folder, 'dir')
        mkdir(results_folder);
    end
    
    % Results storage for this position (both thresholds)
    results.position = current_pos;
    results.zeta_dB = zeta_values_dB;
    results.clutter_counts = clutter_counts;
    results.clutter_names = clutter_names;
    
    % Small threshold (50 cm)
    results.detection_rate_50cm = zeros(num_snr, num_clutter);
    results.mean_error_50cm = zeros(num_snr, num_clutter);
    results.std_error_50cm = zeros(num_snr, num_clutter);
    
    % Large threshold (2 m)
    results.detection_rate_2m = zeros(num_snr, num_clutter);
    results.mean_error_2m = zeros(num_snr, num_clutter);
    results.std_error_2m = zeros(num_snr, num_clutter);
    
    results.actual_SNR_dB = zeros(num_snr, num_clutter);
    
    %% Main Loop for this position
    total_configs = num_snr * num_clutter;
    config_count = 0;
    
    fprintf('\nRunning %d configurations (%d SNR × %d Clutter)...\n', ...
        total_configs, num_snr, num_clutter);
    fprintf('Each configuration: %d trials\n\n', num_trials);
    
    for clutter_idx = 1:num_clutter
        num_clutter_objs = clutter_counts(clutter_idx);
        fprintf('\n--- Clutter: %s (%d objects) ---\n', ...
            clutter_names{clutter_idx}, num_clutter_objs);
        
        for snr_idx = 1:num_snr
            config_count = config_count + 1;
            zeta_dB = zeta_values_dB(snr_idx);
            
            fprintf('[%2d/%2d] ζ=%2d dB, Clutter=%2d ... \n', ...
                config_count, total_configs, zeta_dB, num_clutter_objs);
            
            errors = zeros(num_trials, 1);
            signal_powers = zeros(num_trials, 1);
            noise_powers = zeros(num_trials, 1);
            
            for trial = 1:num_trials
                params = initialize_parameters(num_clutter_objs);
                
                % Override radar position
                params.pos_trx = current_pos;
                
                % Recalculate true distance and antenna orientation
                params.true_d = norm(params.pos_ris - params.pos_trx);
                dir_vec = params.pos_ris - params.pos_trx;
                dir_vec = dir_vec / norm(dir_vec);
                params.antenna_orientation_xyz = dir_vec;
                az_rad = atan2(dir_vec(2), dir_vec(1));
                el_rad = asin(dir_vec(3));
                params.antenna_orientation = [rad2deg(az_rad); rad2deg(el_rad)];
                
                params.zeta_db = zeta_dB;
                params.zeta_linear = db2pow(zeta_dB);
                params.is_ris_active = (zeta_dB > 1);
                
                d = norm(params.pos_ris - params.pos_trx);
                path_loss = (params.lambda / (4*pi*d))^2;
                G_ant = db2pow(params.G_trx_dbi);
                G_ris = params.zeta_linear * params.N_az_ris * params.N_el_ris;
                P_tx = db2pow(params.P_tx_dbm - 30);
                P_signal = P_tx * G_ant * path_loss * G_ris * path_loss * G_ant;
                
                signal_powers(trial) = P_signal;
                noise_powers(trial) = params.noise_power_W;
                
                Y = run_simulation_loop(params);
                [Y_best, d_hat, theta_hat, x_UE_est, P_ave, m_hat_az, m_hat_el] = process_radar_data(params, Y);
                
                errors(trial) = norm(x_UE_est - params.pos_trx);
            end
            
            avg_SNR_dB = 10*log10(mean(signal_powers) / mean(noise_powers));
            results.actual_SNR_dB(snr_idx, clutter_idx) = avg_SNR_dB;
            
            % Evaluate for 50 cm threshold
            detected_50cm = errors < threshold_small;
            results.detection_rate_50cm(snr_idx, clutter_idx) = sum(detected_50cm) / num_trials * 100;
            if results.detection_rate_50cm(snr_idx, clutter_idx) < 30
                results.detection_rate_50cm(snr_idx, clutter_idx) = 0;
            end

            
            if any(detected_50cm)
                results.mean_error_50cm(snr_idx, clutter_idx) = mean(errors(detected_50cm));
                results.std_error_50cm(snr_idx, clutter_idx) = std(errors(detected_50cm));
            else
                results.mean_error_50cm(snr_idx, clutter_idx) = NaN;
                results.std_error_50cm(snr_idx, clutter_idx) = NaN;
            end
            
            % Evaluate for 2 m threshold
            detected_2m = errors < threshold_large;
            results.detection_rate_2m(snr_idx, clutter_idx) = sum(detected_2m) / num_trials * 100;

            if results.detection_rate_2m(snr_idx, clutter_idx) < 30
                results.detection_rate_2m(snr_idx, clutter_idx) = 0;
            end
            
            if any(detected_2m)
                results.mean_error_2m(snr_idx, clutter_idx) = mean(errors(detected_2m));
                results.std_error_2m(snr_idx, clutter_idx) = std(errors(detected_2m));
            else
                results.mean_error_2m(snr_idx, clutter_idx) = NaN;
                results.std_error_2m(snr_idx, clutter_idx) = NaN;
            end
            
            % Display results
            fprintf('Det(50cm): %5.1f%%, Det(2m): %5.1f%%, ', ...
                results.detection_rate_50cm(snr_idx, clutter_idx), ...
                results.detection_rate_2m(snr_idx, clutter_idx));
            
            if any(detected_50cm)
                fprintf('Err(50cm): %5.1f±%.1f cm, ', ...
                    results.mean_error_50cm(snr_idx, clutter_idx)*100, ...
                    results.std_error_50cm(snr_idx, clutter_idx)*100);
            end                    
        end
    end
    
    %% Summary for this position
    fprintf('\n========================================\n');
    fprintf('BENCHMARK COMPLETE FOR POSITION %d\n', pos_idx);
    fprintf('========================================\n\n');
    
    %% Plot Results for this position
    colors = lines(num_clutter);
    
    % Figure 1: Detection Rate vs SNR (50 cm threshold)
    figure('Name', sprintf('Pos%d: Detection Rate vs SNR (50cm)', pos_idx), ...
        'Position', [100 100 800 600]);
    hold on; grid on;
    for c = 1:num_clutter
        plot(results.actual_SNR_dB(:, c), results.detection_rate_50cm(:, c), ...
            '-o', 'LineWidth', 2, 'MarkerSize', 8, ...
            'Color', colors(c,:), 'DisplayName', ...
            sprintf('%s (%d obj)', clutter_names{c}, clutter_counts(c)));
    end
    xlabel('Actual SNR (dB)'); ylabel('Detection Rate (%)');
    title(sprintf('Detection Rate vs SNR (50cm) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    legend('Location', 'best');
    ylim([0 105]);
    hold off;
    
    % Figure 2: Detection Rate vs SNR (2 m threshold)
    figure('Name', sprintf('Pos%d: Detection Rate vs SNR (2m)', pos_idx), ...
        'Position', [120 120 800 600]);
    hold on; grid on;
    for c = 1:num_clutter
        plot(results.actual_SNR_dB(:, c), results.detection_rate_2m(:, c), ...
            '-s', 'LineWidth', 2, 'MarkerSize', 8, ...
            'Color', colors(c,:), 'DisplayName', ...
            sprintf('%s (%d obj)', clutter_names{c}, clutter_counts(c)));
    end
    xlabel('Actual SNR (dB)'); ylabel('Detection Rate (%)');
    title(sprintf('Detection Rate vs SNR (2m) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    legend('Location', 'best');
    ylim([0 105]);
    hold off;
    
    % Figure 3: Mean Error vs SNR (50 cm threshold)
    figure('Name', sprintf('Pos%d: Mean Error vs SNR (50cm)', pos_idx), ...
        'Position', [150 150 800 600]);
    hold on; grid on;
    for c = 1:num_clutter
        valid_idx = ~isnan(results.mean_error_50cm(:, c));
        if any(valid_idx)
            plot(results.actual_SNR_dB(valid_idx, c), ...
                 results.mean_error_50cm(valid_idx, c)*100, ...
                '-o', 'LineWidth', 2, 'MarkerSize', 8, ...
                'Color', colors(c,:), 'DisplayName', ...
                sprintf('%s (%d obj)', clutter_names{c}, clutter_counts(c)));
        end
    end
    xlabel('Actual SNR (dB)'); ylabel('Mean Localization Error (cm)');
    title(sprintf('Localization Accuracy vs SNR (50cm) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    legend('Location', 'best');
    hold off;
    
    % Figure 4: Mean Error vs SNR (2 m threshold)
    figure('Name', sprintf('Pos%d: Mean Error vs SNR (2m)', pos_idx), ...
        'Position', [170 170 800 600]);
    hold on; grid on;
    for c = 1:num_clutter
        valid_idx = ~isnan(results.mean_error_2m(:, c));
        if any(valid_idx)
            plot(results.actual_SNR_dB(valid_idx, c), ...
                 results.mean_error_2m(valid_idx, c)*100, ...
                '-s', 'LineWidth', 2, 'MarkerSize', 8, ...
                'Color', colors(c,:), 'DisplayName', ...
                sprintf('%s (%d obj)', clutter_names{c}, clutter_counts(c)));
        end
    end
    xlabel('Actual SNR (dB)'); ylabel('Mean Localization Error (cm)');
    title(sprintf('Localization Accuracy vs SNR (2m) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    legend('Location', 'best');
    hold off;
    
    % Figure 5: Heatmap of Detection Rate (50 cm)
    figure('Name', sprintf('Pos%d: Detection Rate Heatmap (50cm)', pos_idx), ...
        'Position', [200 200 700 500]);
    imagesc(results.detection_rate_50cm');
    colorbar; colormap('jet');
    xlabel('RIS Gain ζ (dB)'); ylabel('Clutter Level');
    title(sprintf('Detection Rate (50cm) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    xticks(1:num_snr);
    xticklabels(arrayfun(@num2str, zeta_values_dB, 'UniformOutput', false));
    yticks(1:num_clutter);
    yticklabels(clutter_names);
    set(gca, 'FontSize', 10);
    
    for s = 1:num_snr
        for c = 1:num_clutter
            text(s, c, sprintf('%.0f%%', results.detection_rate_50cm(s, c)), ...
                'HorizontalAlignment', 'center', 'Color', 'white', ...
                'FontWeight', 'bold', 'FontSize', 9);
        end
    end
    
    % Figure 6: Heatmap of Detection Rate (2 m)
    figure('Name', sprintf('Pos%d: Detection Rate Heatmap (2m)', pos_idx), ...
        'Position', [220 220 700 500]);
    imagesc(results.detection_rate_2m');
    colorbar; colormap('jet');
    xlabel('RIS Gain ζ (dB)'); ylabel('Clutter Level');
    title(sprintf('Detection Rate (2m) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    xticks(1:num_snr);
    xticklabels(arrayfun(@num2str, zeta_values_dB, 'UniformOutput', false));
    yticks(1:num_clutter);
    yticklabels(clutter_names);
    set(gca, 'FontSize', 10);
    
    for s = 1:num_snr
        for c = 1:num_clutter
            text(s, c, sprintf('%.0f%%', results.detection_rate_2m(s, c)), ...
                'HorizontalAlignment', 'center', 'Color', 'white', ...
                'FontWeight', 'bold', 'FontSize', 9);
        end
    end
    
    % Figure 7: Heatmap of Mean Error (50 cm)
    figure('Name', sprintf('Pos%d: Mean Error Heatmap (50cm)', pos_idx), ...
        'Position', [250 250 700 500]);
    error_cm = results.mean_error_50cm * 100;
    imagesc(error_cm');
    colorbar; colormap('hot');
    xlabel('RIS Gain ζ (dB)'); ylabel('Clutter Level');
    title(sprintf('Mean Localization Error (50cm) - Position [%.1f, %.1f, %.1f]', ...
        current_pos(1), current_pos(2), current_pos(3)));
    xticks(1:num_snr);
    xticklabels(arrayfun(@num2str, zeta_values_dB, 'UniformOutput', false));
    yticks(1:num_clutter);
    yticklabels(clutter_names);
    set(gca, 'FontSize', 10);
    
    for s = 1:num_snr
        for c = 1:num_clutter
            if ~isnan(error_cm(s, c))
                text(s, c, sprintf('%.1f', error_cm(s, c)), ...
                    'HorizontalAlignment', 'center', 'Color', 'white', ...
                    'FontWeight', 'bold', 'FontSize', 9);
            else
                text(s, c, 'N/A', ...
                    'HorizontalAlignment', 'center', 'Color', 'white', ...
                    'FontWeight', 'bold', 'FontSize', 9);
            end
        end
    end
    
    %% Save Results for this position
    if save_results
        save(fullfile(results_folder, 'unified_benchmark_results.mat'), 'results');
        
        % Save figures
        fig_files = {'detection_rate_vs_snr_50cm', 'detection_rate_vs_snr_2m', ...
                     'mean_error_vs_snr_50cm', 'mean_error_vs_snr_2m', ...
                     'detection_heatmap_50cm', 'detection_heatmap_2m', ...
                     'error_heatmap_50cm'};
        all_figs = findobj('Type', 'figure');
        for f = 1:min(7, length(all_figs))
            saveas(all_figs(end-f+1), fullfile(results_folder, [fig_files{f} '.png']));
            savefig(all_figs(end-f+1), fullfile(results_folder, [fig_files{f} '.fig']));
        end
                
        % Close figures for this position to avoid clutter
        close all;
    end
    
end
