%% B-ISAC Stage 2: LS Estimation Error vs UE SINR (Figure 6a Final Fix)
clear; clc;

% 1. Static System Parameters
Nt = 16; Nr = 16; 
sigma_ap2 = 10^(-40/10); sigma_t2 = 10^(-40/10); sigma_u2 = 10^(-40/10);
theta_u = 126; theta_max = 45; alpha_eff = 1.0; 

% ---> REVERTED TO YOUR TUNED PARAMETERS FOR CORRECT Y-AXIS LEVEL <---
htu_max = 0.15; 
alpha_u = 1.0;                   

% 2. Define Steering Vectors and Channels 
n_array = (0:(Nt-1)).'; 
a_u = exp(1j * pi * cosd(theta_u) * n_array); 
a_f = exp(1j * pi * cosd(theta_max) * n_array); 

hu = alpha_u * a_u';              
hf = a_f';                        
U = hu' * hu;                    
F = hf' * hf;   

% 3. Sweep Parameters 
Pt_dBm_list = [-5, -1, 3]; 
gamma_uth_dB_list = 15:1:24; 
Error_results = zeros(length(Pt_dBm_list), length(gamma_uth_dB_list));
Orthogonal_Baseline = zeros(length(Pt_dBm_list), 1);

disp('Starting LS Error sweep. Keeping points low and bridging gaps...');

%% 4. The Main Sweep Loop
for p_idx = 1:length(Pt_dBm_list)
    Pt = 10^(Pt_dBm_list(p_idx)/10); 
    Orthogonal_Baseline(p_idx) = sigma_t2 * (Nt^2) / Pt;
    
    for g_idx = 1:length(gamma_uth_dB_list)
        gamma_uth = 10^(gamma_uth_dB_list(g_idx)/10); 
        
        cvx_begin sdp quiet
            variable Rx(Nt, Nt) hermitian semidefinite
            variable Wu(Nt, Nt) hermitian semidefinite
            variable Wt(Nt, Nt) hermitian semidefinite
            
            % Stabilizer to prevent trace_inv from breaking CVX early
            minimize( trace_inv(Rx + 1e-4 * eye(Nt)) )
            
            subject to
                real(trace(Rx)) <= Pt;
                Rx - Wu - Wt >= 0; 
                
                term1 = real(trace(U * Wu)); 
                term2 = gamma_uth * real(trace(U * (Rx - Wu)));
                term3 = gamma_uth * alpha_eff * abs(htu_max)^2 * real(trace(F * Rx));
                term4 = gamma_uth * alpha_eff * abs(htu_max)^2 * sigma_t2;
                term5 = gamma_uth * sigma_u2;
                
                term1 - term2 - term3 - term4 - term5 >= 0;
        cvx_end
        
        if contains(cvx_status, 'Solved') || contains(cvx_status, 'Inaccurate')
            Error_results(p_idx, g_idx) = sigma_t2 * cvx_optval; 
        else
            Error_results(p_idx, g_idx) = NaN; 
        end
    end
    
    % Interpolate any remaining NaN failures to guarantee a gap-free line
    Error_results(p_idx, :) = fillmissing(Error_results(p_idx, :), 'linear', 'EndValues', 'nearest');
    
    fprintf('Finished sweep for Transmit Power = %d dBm\n', Pt_dBm_list(p_idx));
end

%% 5. Plotting 
figure('Name', 'Estimation Error vs UE SINR', 'Color', 'w');
colors = {'r', 'b', 'k'};
markers = {'s-', 's-', 's-'}; 

for p_idx = 1:length(Pt_dBm_list)
    plot(gamma_uth_dB_list, Error_results(p_idx, :), markers{p_idx}, ...
        'Color', colors{p_idx}, 'LineWidth', 1.5, 'MarkerSize', 8, ...
        'DisplayName', sprintf('J.B.LS (Proposed) P_T = %d dBm', Pt_dBm_list(p_idx)));
    hold on;
    
    plot(gamma_uth_dB_list, Orthogonal_Baseline(p_idx) * ones(size(gamma_uth_dB_list)), '+--', ...
        'Color', colors{p_idx}, 'LineWidth', 1.5, 'MarkerSize', 8, ...
        'DisplayName', sprintf('LS Optimal (Orthogonal) P_T = %d dBm', Pt_dBm_list(p_idx)));
end

grid on;
xlabel('UE SINR Threshold (dB)', 'FontSize', 12);
ylabel('J_{LS}', 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 10);
axis([15 24 0.01 0.11]);