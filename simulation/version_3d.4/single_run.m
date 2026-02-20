% RIS-aided FMCW Radar Self-Localization Simulation with Synchronization
% Main
%All functions are included in this file
%The code starts here
clear;
params = initialize_parameters(10);

   %% Run simulation
   [Y] = run_simulation_loop(params);

   % Process radar data
   [Y_best, d_hat, theta_hat, x_UE_est, P_ave, m_hat,] = ...
       process_radar_data(params, Y);

   
plot_results(params, Y_best, d_hat, theta_hat, x_UE_est, P_ave);

