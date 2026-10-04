%% B-ISAC Novelty Stage 2: NTN/UAV Tag Estimation (P2 Monte Carlo)
% This script evaluates the Least Squares (LS) Estimation error (Problem P2.1) 
% over an aerial NTN channel using a Monte Carlo loop.
clear; clc;

%% 1. System Parameters
num_realizations = 30;   
Nt = 16; Nr = 16; 
S_W = 4; S_L = 4;        

% Power Sweep Array (Instead of fixed power)
Pt_dBm_sweep = 25:5:45; 
sigma_ap2 = 10^(-100/10); 
sigma_t2  = 10^(-100/10); 
sigma_u2  = 10^(-100/10);

alpha_eff = 1.0; 
L = 10;                  
gamma_uth_dB = 18;       
gamma_uth = 10^(gamma_uth_dB/10);

f_c = 3e9;               
c = 3e8;               
lambda = c / f_c;
d = lambda / 2;          
K_dB = 10;               
K_linear = 10^(K_dB / 10);

pos_Tag = [50, 0, 0];
pos_UE  = [0, 50, 0];

% We will test two specific UAV altitudes
altitudes = [50, 100]; 
avg_J_LS_results = zeros(length(altitudes), length(Pt_dBm_sweep));

%% 2. Monte Carlo Simulation Loop
for alt_idx = 1:length(altitudes)
    H = altitudes(alt_idx);
    pos_AP = [0, 0, H]; 
    
    fprintf('\n==================================================\n');
    fprintf('Testing AP Altitude: %d meters\n', H);
    
    for p_idx = 1:length(Pt_dBm_sweep)
        Pt = 10^(Pt_dBm_sweep(p_idx)/10); 
        current_J_LS_array = zeros(num_realizations, 1);
        
        for i = 1:num_realizations
            [h_f, h_b, h_u, h_tu] = generate_NTN_channel(pos_AP, pos_Tag, pos_UE, lambda, d, K_linear, S_W, S_L);
            U = h_u * h_u'; 
            F = h_f * h_f'; 
            htu_power = norm(h_tu)^2; 

            cvx_begin sdp quiet
                variable Rx(Nt, Nt) hermitian semidefinite
                variable Wu(Nt, Nt) hermitian semidefinite
                variable Wt(Nt, Nt) hermitian semidefinite
                
                minimize( trace_inv(Rx + 1e-8 * eye(Nt)) )
                subject to
                    real(trace(Rx)) <= Pt;
                    Rx - Wu - Wt >= 0; 
                    
                    term1 = real(trace(U * Wu)); 
                    term2 = gamma_uth * real(trace(U * (Rx - Wu)));
                    term3 = gamma_uth * alpha_eff * htu_power * real(trace(F * Rx));
                    term4 = gamma_uth * alpha_eff * htu_power * sigma_t2;
                    term5 = gamma_uth * sigma_u2;
                    
                    term1 - term2 - term3 - term4 - term5 >= 0;
            cvx_end
            
            if strcmp(cvx_status, 'Solved') || strcmp(cvx_status, 'Inaccurate/Solved')
                scalar_multiplier = (Nr * (sigma_ap2 + alpha_eff * norm(h_b)^2 * sigma_t2)) / (alpha_eff * L);
                current_J_LS_array(i) = scalar_multiplier * real(trace(inv(Rx + 1e-8*eye(Nt)))); 
            else
                current_J_LS_array(i) = NaN; 
            end
        end
        
        % Average valid runs
        avg_J_LS_results(alt_idx, p_idx) = mean(current_J_LS_array(~isnan(current_J_LS_array)));
        fprintf('  Power %d dBm -> Mean J_LS: %e\n', Pt_dBm_sweep(p_idx), avg_J_LS_results(alt_idx, p_idx));
    end
end

%% 3. Plotting the Results
figure('Name', 'NTN B-ISAC: P2 Power Impact', 'Color', 'w');
semilogy(Pt_dBm_sweep, avg_J_LS_results(1, :), '-ob', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b'); hold on;
semilogy(Pt_dBm_sweep, avg_J_LS_results(2, :), '-sr', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Average Estimation Error (J_{LS})', 'FontWeight', 'bold');
title('Stage 2: LS Estimation Error vs. Transmit Power', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);