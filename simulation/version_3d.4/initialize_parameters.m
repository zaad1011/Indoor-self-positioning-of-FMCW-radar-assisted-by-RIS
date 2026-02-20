function params = initialize_parameters(num_clutter)
%% INITIALIZE_PARAMETERS Initializes all system parameters

%% Realism settings
params.add_ris_body_reflection = true;

params.quantization_bits = 1; % 0 or 1
params.add_SI = true;
params.add_clutter = true;
params.add_walls = true;
params.add_multipath = true; 
params.add_ris_thermal_noise = true; % only if RIS is active

params.num_clutter = num_clutter;

%% Radar Waveform Parameters
params.fc = 60e9;
params.c = physconst('Lightspeed');
params.lambda = params.c / params.fc;
params.T = 2e-6; % Single chirp duration (tau)
params.T_idle = 1e-6;  % Idle time between chirps
params.T_c = params.T + params.T_idle; % Full radar time of

%% Setup
params.fs_hw = 500e6; % radar sampling frequency
params.fs_sim = 8e9; % simulation sampling frequency (real time, bigger = better results)
params.N = round(params.T*params.fs_hw);
params.N_sim = round(params.T*params.fs_sim);
params.K = 8;
params.N_discard = 3;
params.start_idx_main_az = 1;
params.start_idx_main_el = 1;

%% DFT, Power, and Sweep Parameters
params.B = 3.4345e9;
params.NDFT = params.N*4;
params.KDFT = params.K*4;
params.delta_phi = 2;
params.P_tx_dbm = 20;
params.K_slope = params.B / params.T;
params.phi_az_sweeps = -45:params.delta_phi:45; % M_az sweeps
params.phi_el_sweeps = -30:params.delta_phi:30; % M_el sweeps
params.M_az = numel(params.phi_az_sweeps);
params.M_el = numel(params.phi_el_sweeps);
params.M = params.M_az *params.M_el;

%% Tx/Rx & Channel Parameters
params.G_trx_dbi = 4.7712;
params.RxNoiseFigure = 12;
params.RxGain = 14;
params.SI_coupling_db = -40;
params.tau_SI_ns = 0.5;
params.SI_phase_std_deg = 0.5;

params.leak_db = -60;        
params.leak_delay_ns = 1;     

%% RIS & Target Parameters
params.N_az_ris = 16;
params.N_el_ris = 4;
params.zeta_db = 45;
params.tau_RB_ns = 1.78;
params.tau_RB = params.tau_RB_ns * 1e-9;
params.tau_RB_error_std_ns = 0.1;
params.Delta_ns = 0.33;

%% Geometry
params.platform_height = 1.5;
params.pos_trx = [0; 0.01; 1.5];
params.pos_ris = [0; 9.5; params.platform_height];

%========= radar knows where to point based on signature from the
%RIS
dir_vec = params.pos_ris - params.pos_trx;
dir_vec = dir_vec / norm(dir_vec);

% Store Cartesian unit vector for calculations
params.antenna_orientation_xyz = dir_vec;

% Convert to azimuth/elevation in degrees
az_rad = atan2(dir_vec(2), dir_vec(1));       % azimuth in radians
el_rad = asin(dir_vec(3));                    % elevation in radians

params.antenna_orientation = [rad2deg(az_rad); rad2deg(el_rad)];
params.true_d = norm(params.pos_ris - params.pos_trx);
params.ue_array = phased.CosineAntennaElement(...
    'FrequencyRange', [50e9 80e9], ...
    'CosinePower', [1.5 1.5]); 
params.radiator = phased.Radiator(...
'Sensor', params.ue_array, ...
'OperatingFrequency', params.fc, ...
'PropagationSpeed', params.c);

params.collector = phased.Collector(...
'Sensor', params.ue_array, ...
'OperatingFrequency', params.fc, ...
'PropagationSpeed', params.c);

%% Clutter 
% Clutter targets
params.rcs_ris_body = 0.5;

if params.add_clutter
    % Predefined clutter positions and RCS values
    predefined_clutter = [
        % [x,    y,    z,   rcs]
        -3.5,  2.0,  1.0,  0.05;   % 1: small object
         2.0,  3.5,  0.8,  0.3;    % 2: furniture
        -1.5,  6.0,  1.2,  0.08;   % 3: small object
         1,  7.0,  2.0,  1.5;    % 4: metal object
        -2.0,  1.5,  1.5,  0.2;    % 5: furniture
         1.0,  8.0,  0.7,  0.06;   % 6: small object
         3.0,  2.5,  1.8,  0.4;    % 7: furniture
        -3.0,  5.5,  1.0,  2.0;    % 8: metal object
         0.5,  3.0,  2.2,  0.15;   % 9: furniture
        -1.0,  7.5,  1.3,  0.07;   % 10: small object
         2.5,  5.0,  1.6,  0.35;   % 11: furniture
        -2.5,  8.5,  0.9,  1.2     % 12: metal object
    ];
    
    % Use only the first num_clutter objects
    num_to_use = min(params.num_clutter, size(predefined_clutter, 1));
    
    params.clutter_targets = struct('pos', {}, 'rcs', {});
    
    for c = 1:num_to_use
        params.clutter_targets(c).pos = predefined_clutter(c, 1:3)';
        params.clutter_targets(c).rcs = predefined_clutter(c, 4);
    end
    
    params.clutter_platforms = cell(1, num_to_use);
    params.clutter_targets_obj = cell(1, num_to_use);
    
    for c = 1:num_to_use
        params.clutter_platforms{c} = phased.Platform('InitialPosition', params.clutter_targets(c).pos, 'Velocity', [0;0;0]);
        params.clutter_targets_obj{c} = phased.RadarTarget('MeanRCS', params.clutter_targets(c).rcs, ...
            'Model', 'Nonfluctuating', 'PropagationSpeed', params.c, 'OperatingFrequency', params.fc);
    end
end
% Constant Gamma Clutter 
if params.add_clutter
    params.gamma_clutter_db = -20;       
    params.clutter_gamma = phased.ConstantGammaClutter(...
       'Sensor', params.ue_array, ...
       'PropagationSpeed', params.c, ...
       'OperatingFrequency', params.fc, ...
       'SampleRate', params.fs_sim, ... 
       'Gamma', params.gamma_clutter_db, ...
       'PlatformHeight', params.platform_height, ...
       'TransmitSignalInputPort', true);
else
   params.clutter_gamma = [];
end

% Multipath - Clutter-to-Clutter reflections
params.multipath_max_paths = 5000; 

%% Phased Array System Toolbox Objects
params.wav = phased.FMCWWaveform('SampleRate', params.fs_sim, 'SweepBandwidth', params.B, 'SweepTime', params.T);
params.P_tx_W = db2pow(params.P_tx_dbm - 30);
params.tx = phased.Transmitter('PeakPower', params.P_tx_W, 'Gain', params.G_trx_dbi);
params.rx = phased.ReceiverPreamp('Gain', params.RxGain, 'NoiseFigure', params.RxNoiseFigure, 'SampleRate', params.fs_sim);

%% Channel Models 
params.chan_ris = phased.FreeSpace('OperatingFrequency', params.fc, 'SampleRate', params.fs_sim, 'PropagationSpeed', params.c, 'TwoWayPropagation', false);
params.chan_passive = phased.FreeSpace('OperatingFrequency', params.fc, 'SampleRate', params.fs_sim, 'PropagationSpeed', params.c, 'TwoWayPropagation', true);

%% RIS Geometry: 2D plane of elements
params.ris_body_target_obj = phased.RadarTarget(...
    'MeanRCS', params.rcs_ris_body, ...
    'Model', 'Nonfluctuating', ...
    'PropagationSpeed', params.c, ...
    'OperatingFrequency', params.fc);
dx = params.lambda/2; dz = params.lambda/2;
[ix, iz] = meshgrid((0:params.N_az_ris-1)*dx - (params.N_az_ris-1)*dx/2,...
 (0:params.N_el_ris-1)*dz - (params.N_el_ris-1)*dz/2);
params.X_RIS = [ix(:)'; zeros(1, numel(ix)); iz(:)']; 

%% Precompute params
params.zeta_linear = db2pow(params.zeta_db);
params.n_vec = (0:params.N-1).';
params.n_vec_sim = (0:params.N_sim-1).'; 
params.w_N = hann(params.N);
params.w_K = hann(params.K);
params.filter_min_range = 2;
params.filter_max_range = 17;

params.chirp_library_size = params.K;
params.xref_library = cell(params.chirp_library_size, 1);
params.x_tx_library = cell(params.chirp_library_size, 1);

for k = 1:params.chirp_library_size
    params.xref_library{k} = params.wav();
    params.x_tx_library{k} = params.tx(params.xref_library{k});
end

room_x = [-5,5]; room_y = [0,10]; room_z = [0,3];

% single wall per wall, centered in height and along the wall
wall_area = 5;            % m^2 (assume the biggest reflection will come from the closest 10 m^2 of the wall)
wall_reflectivity = 0.2;    

wall_targets = struct('pos', {}, 'rcs', {});
% south wall
wall_targets(1).pos = [0; 0; mean(room_z)];
wall_targets(1).rcs = wall_reflectivity * wall_area;
% west wall
wall_targets(2).pos = [-5; 5; mean(room_z)];
wall_targets(2).rcs = wall_reflectivity * wall_area;
% east wall
wall_targets(3).pos = [5; 5; mean(room_z)];
wall_targets(3).rcs = wall_reflectivity * wall_area;
% north wall
wall_targets(4).pos = [0; 10; mean(room_z)];
wall_targets(4).rcs = wall_reflectivity * wall_area;

params.wall_targets = wall_targets;
params.num_walls = numel(wall_targets);
    for p = 1:params.num_walls
        params.wall_targets_obj{p} = phased.RadarTarget( ...
            'MeanRCS', params.wall_targets(p).rcs, ...
            'Model', 'Nonfluctuating', ...
            'OperatingFrequency', params.fc, ...
            'PropagationSpeed', params.c );
    end

%% Thermal noise if RIS is active 
params.sigma2_r_dbm = -70;  % in dBm
params.sigma2_r = db2pow(params.sigma2_r_dbm - 30); % Convert to Watts

% Determine if RIS is active
params.is_ris_active = (params.zeta_db > 1);

end