function [Y] = run_simulation_loop(params)
%% Runs the full simulation in 3d (XYZ) 

    M_az = params.M_az; M_el = params.M_el; K = params.K; N = params.N;            
    wav = params.wav; tx = params.tx; rx = params.rx;
    chan_ris = params.chan_ris; rng('shuffle');
    X_RIS = params.X_RIS; zeta_linear = params.zeta_linear; lambda = params.lambda;
    K_slope = params.K_slope; fs_sim = params.fs_sim; fs_hw = params.fs_hw;
    pos_trx = params.pos_trx; pos_ris = params.pos_ris;
    add_ris_body_reflection = params.add_ris_body_reflection;
    ris_body_target_obj = params.ris_body_target_obj; N_sim = params.N_sim;
    add_clutter = params.add_clutter;
    phi_az_sweeps = params.phi_az_sweeps; phi_el_sweeps = params.phi_el_sweeps;
    quantization_bits = params.quantization_bits; add_SI = params.add_SI;
    tau_RB = params.tau_RB;
    add_walls = params.add_walls; add_multipath = params.add_multipath;
    add_ris_thermal_noise = params.add_ris_thermal_noise; is_ris_active = params.is_ris_active;
    radiator = params.radiator;
    collector = params.collector;
    antenna_orientation = params.antenna_orientation;

    %% Pre-compute Clutter
    if add_clutter
    
        clutter_targets_obj = params.clutter_targets_obj;
        clutter_gamma = params.clutter_gamma;
        num_clutter = params.num_clutter;
    
        xref_temp = wav();
        x_tx_temp = tx(xref_temp);
        y_rx_clutter = zeros(N_sim, 1);
    
        % Surface clutter
        y_surface_clutter = clutter_gamma(x_tx_temp);
        len_x = length(x_tx_temp);
        y_surface_clutter = y_surface_clutter(1:min(end, len_x));
        y_rx_clutter(1:length(y_surface_clutter)) = ...
            y_rx_clutter(1:length(y_surface_clutter)) + y_surface_clutter;
    
        % Single bounce: Direct clutter (objects)
        for c_idx = 1:num_clutter
            target_pos = params.clutter_targets(c_idx).pos;
           
            % Apply antenna pattern on transmission
            ang_tx_to_tgt = calculate_angles(pos_trx, target_pos, antenna_orientation);
            x_tx_radiated = radiator(x_tx_temp, ang_tx_to_tgt);
    
            y_to_tgt = chan_ris(x_tx_radiated, pos_trx, target_pos, zeros(3,1), zeros(3,1));
            y_refl = clutter_targets_obj{c_idx}(y_to_tgt);
            y_from_tgt = chan_ris(y_refl, target_pos, pos_trx, zeros(3,1), zeros(3,1));

            % Apply antenna pattern on reception
            ang_rx_from_tgt = calculate_angles(pos_trx, target_pos, antenna_orientation);
            y_rx_tgt = collector(y_from_tgt, ang_rx_from_tgt);
    
            y_rx_clutter(1:length(y_rx_tgt)) = ...
                y_rx_clutter(1:length(y_rx_tgt)) + y_rx_tgt;
        end
    
        % Single bounce: Direct clutter (wall)
        if add_walls
            for wp = 1:params.num_walls
                wall_pos = params.wall_targets(wp).pos;               
                % Apply antenna pattern
                ang_tx_to_wall = calculate_angles(pos_trx, wall_pos, antenna_orientation);
                x_tx_radiated_wall = radiator(x_tx_temp, ang_tx_to_wall);
    
                y_to_wall = chan_ris(x_tx_radiated_wall, pos_trx, wall_pos, zeros(3,1), zeros(3,1));
                y_refl_wall = params.wall_targets_obj{wp}(y_to_wall);
                y_from_wall = chan_ris(y_refl_wall, wall_pos, pos_trx, zeros(3,1), zeros(3,1));
    
                % Apply antenna pattern on reception
                ang_rx_from_wall = calculate_angles(pos_trx, wall_pos, antenna_orientation);
                y_wall_to_ue = collector(y_from_wall, ang_rx_from_wall);
    
                y_rx_clutter(1:length(y_wall_to_ue)) = ...
                    y_rx_clutter(1:length(y_wall_to_ue)) + y_wall_to_ue;
            end
        end
    
        % Multipath: Double bounce clutter-to-clutter
        if add_multipath
            path_count = 0;
            max_paths = params.multipath_max_paths;
    
            for ia = 1:num_clutter
                if path_count >= max_paths, break; end
                posA = params.clutter_targets(ia).pos;
               
                % Apply antenna pattern
                ang_tx_to_A = calculate_angles(pos_trx, posA, antenna_orientation);
                x_tx_radiated_A = radiator(x_tx_temp, ang_tx_to_A);
    
                y_to_A = chan_ris(x_tx_radiated_A, pos_trx, posA, zeros(3,1), zeros(3,1));
                y_refl_A = clutter_targets_obj{ia}(y_to_A);
    
                % A->B->UE chains using cached reflection at A
                for jb = 1:num_clutter
                    if ia == jb || path_count >= max_paths, continue; end
                    posB = params.clutter_targets(jb).pos;
    
                    % Use y_refl_A and propagate A->B and B->UE
                    y_AtoB = chan_ris(y_refl_A, posA, posB, zeros(3,1), zeros(3,1));
                    y_refl_B = clutter_targets_obj{jb}(y_AtoB);
                    y_from_B = chan_ris(y_refl_B, posB, pos_trx, zeros(3,1), zeros(3,1));    
                   
                    % Apply antenna pattern on reception
                    ang_rx_from_B = calculate_angles(pos_trx, posB, antenna_orientation);
                    y_BtoUE = collector(y_from_B, ang_rx_from_B);
            
                    y_rx_clutter(1:length(y_BtoUE)) = ...
                        y_rx_clutter(1:length(y_BtoUE)) + y_BtoUE;
    
                    path_count = path_count + 1;
                end
            end
        end
    else
        y_rx_clutter = zeros(N_sim, 1);
    end


    if add_ris_thermal_noise && is_ris_active
        N_RIS = params.N_az_ris * params.N_el_ris;
        n_ris = sqrt(params.sigma2_r / 2) * (randn(N_sim, 1) + 1i * randn(N_sim, 1));
        ris_noise_amplified = n_ris * sqrt(zeta_linear * N_RIS);
        
        % Apply antenna pattern on RIS noise reception
        ang_rx_from_ris = calculate_angles(pos_trx, pos_ris, antenna_orientation);
        y_ris_noise_prop = chan_ris(ris_noise_amplified, pos_ris, pos_trx, zeros(3,1), zeros(3,1));
        y_rx_ris_noise = collector(y_ris_noise_prop, ang_rx_from_ris);
        else
        y_rx_ris_noise = zeros(N_sim, 1); 
    end

    % Static random phases for quantization breaking
    M = M_az * M_el;
    Y = complex(zeros(N, K, M));
    sweep_count = 0;
    ds_factor = max(1, round(fs_sim / fs_hw));
    phi_rand_static = 2 * pi * rand(size(X_RIS,2),1);

    %% Main Simulation Loop
    for m_el = 1:M_el % loop idx
        phi_el = phi_el_sweeps(m_el); % angle
        phi_el = 90 + phi_el;

        for m_az = 1:M_az % loop idx

            phi_az = phi_az_sweeps(m_az); % angle 
            sweep_count = sweep_count + 1;

            % RIS steering vectors
            phi_az = 90 + phi_az; 
            
            g_phi = (2*pi/lambda) * [cosd(phi_az)*sind(phi_el);
                sind(phi_az)*sind(phi_el);
                cosd(phi_el)];

            % Phase gradient of RIS elements 
            omega_m = exp(-1i * (X_RIS' * g_phi));

            % 1-bit quantization
            if quantization_bits == 1
                omega_m = exp(1i * phi_rand_static).* sign(real(omega_m.* exp(-1i * phi_rand_static)));
            end

            % Compute AoA
            u_aoa = (pos_ris - pos_trx) / norm(pos_ris - pos_trx);
            g_theta = (2*pi / lambda) * u_aoa;
            a_theta = exp(1i * (X_RIS' * g_theta));
            
            ris_refl_scalar = sum(a_theta .* omega_m);
            
            %% Radar waveform generation
            for k = 1:K

            xref = wav();
            x_tx = tx(xref);
            

            % Apply antenna pattern to RIS path
            ang_tx_to_ris = calculate_angles(pos_trx, pos_ris, antenna_orientation);
            x_tx_radiated_ris = radiator(x_tx, ang_tx_to_ris);
            
            y_to_ris = chan_ris(x_tx_radiated_ris, pos_trx, pos_ris, zeros(3,1), zeros(3,1));
            ris_source_signal = y_to_ris * ris_refl_scalar * sqrt(zeta_linear);

            delay_shift = exp(-1i * 2*pi * K_slope * tau_RB * params.n_vec_sim * (1/fs_sim));
            ris_source_signal = ris_source_signal .* delay_shift;

            
            % Self-Interference (SI) Modeling
            if add_SI
                % Only TX-RX leakage
                leak_lin = db2pow(params.leak_db);
                delay_samples_leak = round(params.leak_delay_ns * 1e-9 * fs_sim);     
                delayed_tx_leak = zeros(size(x_tx));
                
                if delay_samples_leak > 0 && delay_samples_leak < length(x_tx)
                    delayed_tx_leak(delay_samples_leak+1:end) = x_tx(1:end-delay_samples_leak);
                elseif delay_samples_leak <= 0
                    delayed_tx_leak = x_tx;
                end
                y_rx_SI = sqrt(leak_lin) * delayed_tx_leak;
                y_rx_SI = rx(y_rx_SI);
            else
                y_rx_SI = zeros(size(x_tx));
            end
            
            % RIS to RX hop with antenna pattern
            y_ris_to_rx = chan_ris(ris_source_signal, pos_ris, pos_trx, zeros(3,1), zeros(3,1));
            
            % Apply antenna pattern on reception from RIS
            ang_rx_from_ris = calculate_angles(pos_trx, pos_ris, antenna_orientation);
            y_rx_ris = collector(y_ris_to_rx, ang_rx_from_ris);
                        
            y_rx_total = y_rx_ris + y_rx_SI + y_rx_ris_noise;
                % Add reflections from actual RIS object
                if add_ris_body_reflection
                    % Apply antenna pattern to RIS body
                    x_tx_radiated_body = radiator(x_tx, ang_tx_to_ris);
                    
                    y_inc_body = chan_ris(x_tx_radiated_body, pos_trx, pos_ris, zeros(3,1), zeros(3,1));
                    y_refl_body = ris_body_target_obj(y_inc_body);
                    y_from_body = chan_ris(y_refl_body, pos_ris, pos_trx, zeros(3,1), zeros(3,1));
                    
                    y_rx_body = collector(y_from_body, ang_rx_from_ris);
                    y_rx_total = y_rx_total + y_rx_body;
                end

                % Inject pre-computed clutter
                if add_clutter
                    y_rx_total = y_rx_total + y_rx_clutter;
                end

                % Signal Processing and Noise
                y_rx_rec = rx(y_rx_total);
                beat_signal_sim = dechirp(y_rx_rec, xref);
                
                N_discard = params.N_discard;   % number of fast-time samples to drop (fs_sim rate)
                beat_signal_sim = beat_signal_sim(N_discard+1:end);
                
                % Remove DC after discard
                beat_signal_sim = beat_signal_sim - mean(beat_signal_sim);
                
                % Downsample to hardware sampling rate
                beat_signal = downsample(beat_signal_sim, ds_factor);
                
                % Keep exactly N samples 
                N_eff = min(N, length(beat_signal));
                beat_signal = beat_signal(1:N_eff);
                beat_signal = beat_signal - mean(beat_signal);

                Y(1:N_eff, k, m_az, m_el) = beat_signal ;
      

            end
        end
    end
end


function angles = calculate_angles(radar_pos, target_pos, antenna_orientation)

    dir_vec = target_pos - radar_pos;
    az_rad = atan2(dir_vec(2), dir_vec(1));  % radians
    az_deg = rad2deg(az_rad);                % convert to degrees
    
    % Elevation from XY plane
    range_xy = sqrt(dir_vec(1)^2 + dir_vec(2)^2);
    el_rad = atan2(dir_vec(3), range_xy);    % radians
    el_deg = rad2deg(el_rad);                % convert to degrees
    
    % Apply antenna orientation offset
    % antenna_orientation = [yaw; pitch; roll] in degrees
    az_deg = az_deg - antenna_orientation(1);
    el_deg = el_deg - antenna_orientation(2);
    az_deg = wrapTo180(az_deg);
    el_deg = wrapTo180(el_deg);
    
    angles = [az_deg; el_deg];
end