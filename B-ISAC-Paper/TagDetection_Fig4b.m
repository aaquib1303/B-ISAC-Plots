%% B-ISAC Stage 1: Probability of Detection vs Transmit Power (Fig 4b Final)
clear; clc;

% 1. Static System Parameters (Restored to your original, perfect physics!)
Nt = 16; Nr = 16; 
sigma_ap2 = 10^(-40/10); sigma_t2 = 10^(-40/10); sigma_u2 = 10^(-40/10);
theta_u = 126; theta_i = 90; htu_max = 0.5; alpha_eff = 1.0; 
Pf = 1e-4; 

% 2. Define Steering Vectors and Channels 
n_array = (0:(Nt-1)).'; 
a_u = exp(1j * pi * cosd(theta_u) * n_array); 
a_i = exp(1j * pi * cosd(theta_i) * n_array); 

alpha_u = 0.8;                   
hu = alpha_u * a_u';              
hf = a_i';                        

U = hu' * hu;                    
F = hf' * hf;   

% 3. Sweep Parameters (Exact 6 thresholds and power limits from the paper)
Pt_dBm_list = -14:1:-9; 
gamma_uth_dB_list = [30, 31, 32, 33, 34, 35]; 

PD_results = zeros(length(gamma_uth_dB_list), length(Pt_dBm_list));
disp('Starting parameter sweep for Fig 4(b)...');

%% 4. The Main Sweep Loop
for g_idx = 1:length(gamma_uth_dB_list)
    gamma_uth = 10^(gamma_uth_dB_list(g_idx)/10); 
    
    for p_idx = 1:length(Pt_dBm_list)
        Pt = 10^(Pt_dBm_list(p_idx)/10); 
        
        % Restored your exact, working CVX block
        cvx_begin sdp quiet
            variable Rw(Nt, Nt) hermitian semidefinite
            variable Wu(Nt, Nt) hermitian semidefinite
            variable Wt(Nt, Nt) hermitian semidefinite 
            variable q nonnegative
            
            minimize( -q )
            
            subject to
                real(trace(Rw)) <= Pt;
                Rw - Wu - Wt >= 0; 
                
                alpha_eff * Nr * real(a_i' * Rw * a_i) - q * alpha_eff * Nr * sigma_t2 - q * sigma_ap2 >= 0;
                
                term1 = real(trace(U * Wu)); 
                term2 = gamma_uth * real(trace(U * (Rw - Wu)));
                term3 = gamma_uth * alpha_eff * abs(htu_max)^2 * real(trace(F * Rw));
                term4 = gamma_uth * alpha_eff * abs(htu_max)^2 * sigma_t2;
                term5 = gamma_uth * sigma_u2;
                
                term1 - term2 - term3 - term4 - term5 >= 0;
        cvx_end
        
        % Extract Results safely
        if contains(cvx_status, 'Solved') || contains(cvx_status, 'Inaccurate')
            q_val = max(q, 0); 
            PD_results(g_idx, p_idx) = 0.5 * erfc( erfcinv(2*Pf) - sqrt(q_val) );
        else
            PD_results(g_idx, p_idx) = NaN; 
        end
    end
    fprintf('Finished sweep for SINR Threshold = %d dB\n', gamma_uth_dB_list(g_idx));
end

%% 5. Plotting (Exact Match to IEEE Paper)
figure('Name', 'Probability of Detection vs Transmit Power', 'Color', 'w');

% Matching the exact colors and markers
colors = {'c', 'r', 'm', '#EDB120', '#D95319', 'b'}; 
markers = {'+-', '*-', 'x-', 'o-', 'd-', 's-'};

for g_idx = 1:length(gamma_uth_dB_list)
    plot(Pt_dBm_list, PD_results(g_idx, :), markers{g_idx}, ...
        'Color', colors{g_idx}, 'LineWidth', 1.5, 'MarkerSize', 8, ...
        'DisplayName', sprintf('UE SINR threshold \\gamma_u=%ddB', gamma_uth_dB_list(g_idx)));
    hold on;
end

grid on;
xlabel('Transmit Power (dBm)', 'FontSize', 12);
ylabel('Probability of detection', 'FontSize', 12);
legend('Location', 'southeast', 'FontSize', 10);

% Matching the exact axis window from the paper
axis([-14 -9 0.1 1.05]);