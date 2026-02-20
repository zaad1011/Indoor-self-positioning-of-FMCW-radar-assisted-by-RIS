# Indoor Self-Positioning of FMCW Radar aided by RIS

This Repository is created to keep track of the files and status of the Bachelor's Thesis of the HKA student Adrian Zagaevschi.  
The aim of the thesis is to develop a simulation  method  for  standalone  radar  self-localization  using RIS as  artificial  landmarks, addressing SLAM limitations in indoor environments (e.g., vision-denied  settings like smoke or  darkness). The implementation employs mathematical formulations primarily derived from the research presented in *"RIS-Enabled Self-Localization with FMCW Radar"* by Hyowon Kim et al.

---

## Files

- **evaluation.m** – Evaluates the performance over multiple trials
- **single_run.m** – Tests the system over a single iteration
- **initialize_parameters.m** – Initializes all system parameters  
- **run_simulation_loop.m** – Simulates the RIS-aided FMCW radar operation  
- **process_radar_data.m** – Performs Range-Doppler processing and estimates position  
- **plot_results.m** – Assists in visualizing simulation results  

---

## Sources

1. *"RIS-Enabled Self-Localization with FMCW Radar"* by Hyowon Kim et al  
2. *"Radar Target Detection Aided by Reconfigurable Intelligent Surfaces"* by Stefano Buzzi et al  
3. *"Reconfigurable Intelligent Surface-Assisted Localization: Technologies, Challenges, and the Road Ahead"* by Teng Ma et al  
4. [https://de.mathworks.com/help/phased/ug/introduction-to-reconfigurable-intelligent-surfaces.html](https://de.mathworks.com/help/phased/ug/introduction-to-reconfigurable-intelligent-surfaces.html)

## RIS or RIS-type models 

https://www.sivers-semiconductors.com/wireless/bfm06010/ = > 60 GHz RF Module (not RIS)

https://tmytek.com/products/components/xrifle-dynamic-ris = > sub-6GHz (3.5 GHz, 4.7 GHz) and mmWave (28 GHz) active RIS 

https://yttek.com/solutions/ecoris/ = > 24.250 - 27.5 GHz active RIS 

