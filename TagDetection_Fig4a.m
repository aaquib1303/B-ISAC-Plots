%% B-ISAC Stage 1: Probability of Detection vs UE SINR (Figure 4a)
clear; clc;

% 1. Static System Parameters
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

% 3. Sweep Parameters
% CHANGE 1: Use all 6 power levels from the paper
Pt_dBm_list = [-15, -14, -13, -12, -11, -10];

% CHANGE 2: Extend sweep range to match paper's x-axis (26 to 33)
gamma_uth_dB_list = 26:0.5:33;



PD_results = zeros(length(Pt_dBm_list), length(gamma_uth_dB_list));
disp('Starting parameter sweep. This will take a moment...');

%% 4. The Main Sweep Loop
for p_idx = 1:length(Pt_dBm_list)
    Pt = 10^(Pt_dBm_list(p_idx)/10); 
    
    for g_idx = 1:length(gamma_uth_dB_list)
        gamma_uth = 10^(gamma_uth_dB_list(g_idx)/10); 
        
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
        
        % --- THE FIX IS HERE ---
        % Accept both perfect solves and numerical limit solves
        if contains(cvx_status, 'Solved') || contains(cvx_status, 'Inaccurate')
            % Recompute gamma_ap explicitly (don't rely on CVX's q directly)
            gamma_ap_val = (alpha_eff * Nr * real(a_i' * Rw * a_i)) / ...
                           (alpha_eff * Nr * sigma_t2 + sigma_ap2);
            gamma_ap_val = max(gamma_ap_val, 0);
            PD_results(p_idx, g_idx) = 0.5 * erfc(erfcinv(2*Pf) - sqrt(gamma_ap_val));
        else
            PD_results(p_idx, g_idx) = NaN;
        end
    end
    fprintf('Finished sweep for Transmit Power = %d dBm\n', Pt_dBm_list(p_idx));
end

%% 5. Plotting (Reproducing Figure 4a)
figure('Name', 'Probability of Detection vs UE SINR', 'Color', 'w');

% Colors and markers matching paper's style
colors  = {[0 0 1], [1 0.6 0], [1 1 0]*0.85, [0.5 0 0.5], [1 0 0], [0 0.8 1]};
markers = {'s-', 'd-', 'o-', 'x-', '*-', '+-'};

for p_idx = 1:length(Pt_dBm_list)
    plot(gamma_uth_dB_list, PD_results(p_idx, :), markers{p_idx}, ...
        'Color', colors{p_idx}, 'LineWidth', 2, 'MarkerSize', 8, ...
        'DisplayName', sprintf('Transmit Power P_T = %d dBm', Pt_dBm_list(p_idx)));
    hold on;
end

grid on;
xlabel('Communication UE SINR threshold', 'FontWeight', 'bold');
ylabel('Probability of detection', 'FontWeight', 'bold');
legend('Location', 'southwest');
ylim([0.4 1.05]);
xlim([26 33]);