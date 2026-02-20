function [d_hat, theta_hat, x_UE_est, P_ave, m_hat] = process_radar_data(params, Y)
%% Performs Range-Doppler processing and estimates position in 2d (XY)

    NDFT = params.NDFT; KDFT = params.KDFT; fs_hw = params.fs_hw;
    K_slope = params.K_slope; c = params.c; phi_az_sweeps = params.phi_az_sweeps;
    pos_ris = params.pos_ris; w_N = params.w_N; w_K = params.w_K;
    tau_RB = params.tau_RB; M = params.M; filter_min_range = params.filter_min_range;
    filter_max_range = params.filter_max_range; Delta_ns = params.Delta_ns;
    
    % Define filtering range
    tau_min = 2 * filter_min_range / c;
    min_range_bin = ceil((K_slope * tau_min / fs_hw) * NDFT);
    tau_max = 2 * filter_max_range / c;
    max_range_bin = floor((K_slope * tau_max / fs_hw) * NDFT);
    
    % Window
    Delta_s = Delta_ns * 1e-9;
    Delta_bins = round((Delta_s * K_slope / fs_hw) * NDFT);
    
    P_ave = zeros(M, 1);
    Z_all = cell(M, 1);  % Store processed spectrum
        
    % Process all sweeps and find best beam
    for m = 1:M        
        % Extract measurement for this sweep
        Y_m = Y(:, :, m);
        K_eff = size(Y_m, 2);

        % Window and FFT
        Y_bar = (w_N * w_K(1:K_eff).') .* Y_m;
        Z_m = fftshift(fft2(Y_bar, NDFT, KDFT), 2);

        % Filter
        if min_range_bin > 1
            Z_m(1:min_range_bin, :) = eps;
        end
        if max_range_bin < NDFT
            Z_m(max_range_bin+1:NDFT, :) = eps;
        end
        
        % Store for final processing
        Z_all{m} = Z_m;
        
        % Calculate power
        abs_Z_m_sq = abs(Z_m).^2;
        [~, local_max_idx] = max(reshape(abs_Z_m_sq(min_range_bin:max_range_bin, :), [], 1));
        [r_idx, ~] = ind2sub(size(abs_Z_m_sq(min_range_bin:max_range_bin, :)), local_max_idx);
        r_idx = r_idx + min_range_bin - 1;
        
        % Integrate power around peak
        r_start = max(1, r_idx - Delta_bins);
        r_end = min(NDFT, r_idx + Delta_bins);
        P_ave(m) = sum(abs_Z_m_sq(r_start:r_end, :), 'all')/ (2 * Delta_s);
        
    end
    
    % Find best beam (maximum power)
    [~, m_hat] = max(P_ave);
    theta_hat = [phi_az_sweeps(m_hat); 0];  % Azimuth angle of best beam
    
    % Use stored processed data for best beam
    Z_m_best = Z_all{m_hat};
    
    % Find peak in best beam for distance/velocity estimation
    [~, idx_best] = max(reshape(abs(Z_m_best).^2, [], 1));
    [i_idx_best, ~] = ind2sub([NDFT, KDFT], idx_best);
    
    % Convert bin index to frequency and then to delay
    b_best = ((i_idx_best-1) / NDFT) * fs_hw;
    tau_FFT = b_best / K_slope;
    
    % Estimate distance (accounting for RIS loopback delay)
    d_hat = (c / 2) * (tau_FFT - tau_RB);
    
    az_rad = deg2rad(theta_hat(1)-90);
    el_rad = deg2rad(90);  
    
    % Convert angles for direction vector
    dir_vec = [cos(az_rad)*sin(el_rad);
               sin(az_rad)*sin(el_rad);
               cos(el_rad)];
    x_UE_est = pos_ris + d_hat * dir_vec; 
    
end