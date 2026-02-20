function plot_results(params, Y_best, d_hat, theta_hat, x_UE_est, P_ave)
%% Generates plots for visualizing results

    NDFT = params.NDFT; KDFT = params.KDFT; fs_hw = params.fs_hw; 
    K_slope = params.K_slope; c = params.c; lambda = params.lambda;
    pos_ris = params.pos_ris; pos_trx = params.pos_trx; true_d = params.true_d;
    add_clutter = params.add_clutter; tau_RB = params.tau_RB; 
    filter_min_range = params.filter_min_range;
    filter_max_range = params.filter_max_range;
    w_N = params.w_N; w_K = params.w_K; T_c = params.T_c;
    phi_az_sweeps = params.phi_az_sweeps; phi_el_sweeps = params.phi_el_sweeps;
    tau_min = 2 * filter_min_range / c; 
    bin_index_float = (K_slope * tau_min / fs_hw) * NDFT;
    min_range_bin = ceil(bin_index_float);
    tau_max = 2 * filter_max_range / c; 
    bin_index_max_float = (K_slope * tau_max / fs_hw) * NDFT;
    max_range_bin = floor(bin_index_max_float);
    total_error = norm(x_UE_est - params.pos_trx);
    fprintf(">>> TOTAL LOCALIZATION ERROR: %.3f m (%.1f cm)\n\n", total_error, total_error*100);

    K_eff = size(Y_best, 2);
    w_K_eff = w_K(1:K_eff);

    %% Plot 1: Range-Doppler Map (Best Sweep) 
    figure("Name", "Range-Doppler Map");
    Z_hat = fftshift(fft2((w_N * w_K_eff.') .* Y_best, NDFT, KDFT), 2);
    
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
    set(gca, 'FontSize', 20,'FontWeight', 'bold')


    xlabel("Velocity (m/s)");
    ylabel("Range (m)");
    title(sprintf("Range-Doppler Map (at best angle: %.1f deg)", theta_hat(1)));
    colorbar; colormap("jet");
    c2 = colorbar;
    c2.Label.String = 'Normalized Power (dB)';

    %% Plot 2: Power vs. RIS Steering Angle (2D Map)
    figure("Name", "Power vs. RIS Steering Angles");
    
    P_ave_dB = 10*log10(abs(P_ave.') + eps);
    P_ave_normalized = P_ave_dB - max(P_ave_dB(:)); 
    
    imagesc(phi_az_sweeps, phi_el_sweeps, P_ave_normalized);

    
    axis xy; xlabel("Azimuth sweep (deg)"); ylabel("Elevation sweep (deg)");
    title("Normalized Power vs. RIS Steering Angles (dB)");
    set(gca, 'FontSize', 20,'FontWeight', 'bold')
    colorbar; colormap("jet");
    c2 = colorbar;
    c2.Label.String = 'Normalized Power (dB)';
    hold on;
    plot(theta_hat(1), theta_hat(2), 'kx', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', 'Max Power');
    legend("show"); hold off;

    %% Plot 3: Position Estimation (3D View)
    figure("Name", "Position Estimation (3D View)");
    plot3(pos_ris(1), pos_ris(2), pos_ris(3), "rs", "MarkerSize",12, "LineWidth", 2, "DisplayName","RIS (Target)");
    hold on;
    plot3(pos_trx(1), pos_trx(2), pos_trx(3), "go", "MarkerSize",12, "LineWidth", 2, "DisplayName","True UE (Radar)");
    plot3(x_UE_est(1), x_UE_est(2), x_UE_est(3), "bx", "MarkerSize",12, "LineWidth", 2, "DisplayName","Estimated UE");
    plot3([pos_ris(1), x_UE_est(1)], [pos_ris(2), x_UE_est(2)], [pos_ris(3), x_UE_est(3)], "b:", "DisplayName","Estimated LOS");
    
    if add_clutter
        clutter_targets = params.clutter_targets;
        base_marker_size = 10; 
        for c_idx = 1:numel(clutter_targets)
            clutter_pos = clutter_targets(c_idx).pos;
            clutter_rcs = clutter_targets(c_idx).rcs;
            current_marker_size = base_marker_size + 10*sqrt(clutter_rcs); 
            if c_idx == 1
                plot3(clutter_pos(1), clutter_pos(2), clutter_pos(3), "rx", "MarkerSize", current_marker_size, "DisplayName", "Clutter");
            else
                plot3(clutter_pos(1), clutter_pos(2), clutter_pos(3), "rx", "MarkerSize", current_marker_size, "HandleVisibility", "off");
            end
        end
    end
    xlim([-5 5]);
    ylim([-1 10]);
    zlim([-1 3]);
    legend("show", "Location","best"); xlabel("x (m)"); ylabel("y (m)"); zlabel("z (m)");
        set(gca, 'FontSize', 20,'FontWeight', 'bold')
     grid on; view(3); title("3D View of Localization");
    figure("Name", "Range Profile (Best Sweep)");

    %% Plot 4 Range profile best sweep
    % Average power across chirps 
    range_power = mean(abs(Z_hat).^2, 2);
    
    % Range axis
    tau_axis = ((0:NDFT-1).' / NDFT) * fs_hw / K_slope;
    range_axis = (c/2) * (tau_axis - tau_RB);
    
    range_power_dB = 10*log10(range_power + eps);
    range_power_dB_norm = range_power_dB - max(range_power_dB);
    plot(range_axis, range_power_dB_norm, 'LineWidth', 2, 'DisplayName', 'Range profile');        
    xline(true_d, 'r--', 'LineWidth', 2, ...
          'DisplayName', 'RIS location');
    
    xlim([0 filter_max_range]);
    xlabel("Range (m)");
    ylabel("Normalized Power (dB)");
    title("Range Profile (Best Sweep)");
    legend("show");
    grid on;
    hold off;
    set(gca, 'FontSize', 30,'FontWeight', 'bold')

    legend("show");
end