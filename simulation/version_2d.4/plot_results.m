function plot_results(params, Y, d_hat, theta_hat, x_UE_est, P_ave, m_hat)
%% Generates plots for visualisation in 2d (XY) 
    
    NDFT = params.NDFT; KDFT = params.KDFT; fs_hw = params.fs_hw; 
    K_slope = params.K_slope; c = params.c; true_d = params.true_d; lambda = params.lambda;
    phi_az_sweeps = params.phi_az_sweeps; pos_ris = params.pos_ris; pos_trx = params.pos_trx;
    add_clutter = params.add_clutter; tau_RB = params.tau_RB; M = params.M;
    w_N = params.w_N; w_K = params.w_K; T_c = params.T_c;filter_min_range = params.filter_min_range;
    filter_max_range = params.filter_max_range;
 
    % Define filtering range
    tau_min = 2 * filter_min_range / c; 
    bin_index_float = (K_slope * tau_min / fs_hw) * NDFT;
    min_range_bin = ceil(bin_index_float);
    tau_max = 2 * filter_max_range / c;
    bin_index_max_float = (K_slope * tau_max / fs_hw) * NDFT;
    max_range_bin = floor(bin_index_max_float);

    K_eff = size(Y, 2);
    w_K_eff = w_K(1:K_eff);
    
    %% Plot 1: Range-Doppler Map (Best Sweep)
    figure("Name", "Range-Doppler Map");
    Z_hat = fftshift(fft2((w_N * w_K_eff.') .* Y(:,:,m_hat), NDFT, KDFT), 2);
    
    if min_range_bin > 0 && min_range_bin < NDFT
        Z_hat(1:min_range_bin, :) = NaN;
    end
    
    if max_range_bin > 0 && max_range_bin < NDFT
        Z_hat(max_range_bin+1:NDFT, :) = NaN;
    end
    
    tau_fft_axis = ( (0:NDFT-1)/NDFT ) * fs_hw / K_slope;
    range_axis_rd = (c/2) * (tau_fft_axis - tau_RB);
    total_error = norm(x_UE_est - pos_trx);
    fprintf("\n--- RESULTS \n");
    fprintf("Estimated Distance to RIS: %.5f m   (True: %.2f m)\n", d_hat, true_d);
    fprintf("Estimated AoD (az,el): [%.2f, %.2f] deg\n", theta_hat(1), theta_hat(2));
    fprintf("Estimated UE Position (X, Y, Z): [%.3f, %.3f, %.3f]\n", x_UE_est(1), x_UE_est(2), x_UE_est(3));
    fprintf("    (True UE Position: [%.2f, %.2f, %.2f])\n", pos_trx(1), pos_trx(2), pos_trx(3));
    fprintf(">>> TOTAL LOCALIZATION ERROR: %.5f m (%.2f cm)\n\n", total_error, total_error*100);
    
    % Velocity Axis
    velocity_axis_rd = (-KDFT/2:KDFT/2-1) * lambda / (2*T_c*KDFT);
    Z_dB = 20*log10(abs(Z_hat) + eps);
    Z_dB_normalized = Z_dB - max(Z_dB(min_range_bin:max_range_bin, :), [], 'all');
    imagesc(velocity_axis_rd, range_axis_rd, Z_dB_normalized);
    axis xy;
    ylim([0, 17]);

    xlabel("Velocity (m/s)");
    ylabel("Range (m)");
    title(sprintf("Range-Doppler Map (at best angle: %.1f deg)", theta_hat(1)));
    set(gca, 'FontSize', 30,'FontWeight', 'bold')
    colorbar; colormap("jet");
    c2 = colorbar;
    c2.Label.String = 'Normalized Power (dB)';

    %% Plot 2: Power vs. RIS Steering Angle (AoD Estimation)
    figure("Name", "Power vs. RIS Steering Angle");
    
    % Normalize power to max for better visualization
    P_ave_db = 10*log10(P_ave);                
    P_ave_normalized_db = P_ave_db - max(P_ave_db);  
    
    plot(phi_az_sweeps, P_ave_normalized_db, "-o", "LineWidth", 2);   
    xlabel("Azimuth sweep (deg)");
    ylabel("Normalized Power (dB)");
    title("RIS Beam Scan Power Profile");
    set(gca, 'FontSize', 30,'FontWeight', 'bold')
    grid on;


    %% Plot 3: Average Range Profile over all sweeps
    figure("Name", "Average Range Profile");
    
    Z_all = zeros(NDFT, M); 
    for m = 1:M
        Y_sweep = Y(:,:,m);
        Z_sweep = fft(w_N .* Y_sweep, NDFT, 1);  % Range FFT
        if min_range_bin > 0 && min_range_bin < NDFT
            Z_sweep(1:min_range_bin, :) = 0;
        end
        if max_range_bin > 0 && max_range_bin < NDFT
            Z_sweep(max_range_bin+1:NDFT, :) = 0;
        end
        Z_avg_sweep = mean(Z_sweep, 2);     
        Z_all(:, m) = abs(Z_avg_sweep).^2;  
    end
     
    
    tau_axis_1D = ( (0:NDFT-1)/NDFT ) * fs_hw / K_slope;
    range_axis = (c/2) * (tau_axis_1D - tau_RB);
    Z_avg_all = max(Z_all, [], 2);
    Z_avg_all_db = 10*log10(Z_avg_all + eps);
    Z_avg_all_db_normalized = Z_avg_all_db - max(Z_avg_all_db);
    plot(range_axis, Z_avg_all_db_normalized, "LineWidth", 2);
    xlabel("Range (m)");
    ylabel('Normalized Power (dB)');
    title("Average Range Profile (all sweeps)");
    set(gca, 'FontSize', 30,'FontWeight', 'bold')
    xlim([0, 15]);
    
    grid on;
    range_bin_width = (c / 2) * (fs_hw / K_slope) / NDFT;

    if add_clutter
        clutter_targets = params.clutter_targets;
        hold on;
        for c_idx = 1:numel(clutter_targets)
            clutter_pos = clutter_targets(c_idx).pos;
            true_clutter_range = norm(clutter_pos - pos_trx);

            k_clutter = round(true_clutter_range / range_bin_width);
            k_clutter = max(1, min(NDFT, k_clutter));
            
            range_bin_center = range_axis(k_clutter);
            
            plot([range_bin_center range_bin_center], ylim, ...
                 'r--', 'LineWidth', 1.5);
        end
        hold off;
    end
    
    
    %% Plot 4: Position Estimation (Top-Down View)
    figure("Name", "Position Estimation");
    plot(pos_ris(1), pos_ris(2), "rs", "MarkerSize",12, "LineWidth", 2, "DisplayName","RIS (Target)");
    hold on;
    plot(pos_trx(1), pos_trx(2), "go", "MarkerSize",12, "LineWidth", 2, "DisplayName","True UE (Radar)");
    plot(x_UE_est(1), x_UE_est(2), "bx", "MarkerSize",12, "LineWidth", 2, "DisplayName","Estimated UE");
    
    plot([pos_ris(1), x_UE_est(1)], [pos_ris(2), x_UE_est(2)], "b:", "DisplayName","Estimated LOS");
    
    if add_clutter
        base_marker_size = 4;
        for c_idx = 1:numel(clutter_targets)
            clutter_pos = clutter_targets(c_idx).pos;
            clutter_rcs = clutter_targets(c_idx).rcs;
            current_marker_size = base_marker_size + 10*sqrt(clutter_rcs); 
            if c_idx == 1
                plot(clutter_pos(1), clutter_pos(2), "rx", ...
                    "MarkerSize", current_marker_size, "DisplayName", "Clutter");
            else
                plot(clutter_pos(1), clutter_pos(2), "rx", ...
                    "MarkerSize", current_marker_size, "HandleVisibility", "off");
            end
        end
    end
    
    legend("show", "Location","best");
    xlabel("x (m)");
    axis equal;
    xlim([-5, 5]);
    ylim([0, 10]);
    ylabel("y (m)");
        set(gca, 'FontSize', 30,'FontWeight', 'bold')


    grid on;
    title("Top-Down View of Localization");
end