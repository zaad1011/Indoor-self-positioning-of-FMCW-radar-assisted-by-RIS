% RIS-aided FMCW Radar Self-Localization Simulation
% Main
%All functions are included in this file
%The code starts here

clear
params = initialize_parameters(0);

   %% Run simulation
   fprintf('  Simulating at %.2f GHz...\n', params.fc/1e9);
   [Y] = run_simulation_loop(params);

   % Process radar data
   [d_hat, theta_hat, x_UE_est, P_ave, m_hat] = ...
       process_radar_data(params, Y);

plot_results(params, Y, d_hat, theta_hat, x_UE_est, P_ave, m_hat);
