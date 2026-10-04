%% B-ISAC Stage 3: Convergence of Algorithm 3 (Figure 10b - Outer AO/FP Loop)
clear; clc; close all;

Nt = 16; Nr = 16;

% Noise power levels in Watts (-40 dBW = 10^-4 W)
sigma_ap2 = 10^(-40/10); 
sigma_t2  = 10^(-40/10); 
sigma_u2  = 10^(-40/10);

% 2. Increase backscatter reflection efficiency and channel coupling
%    This forces tag backscatter interference to scale linearly with Pu (and PT),
%    causing PT to cancel out in the SINR ratio and flattening the 0 vs 5 dBm gap.
alpha_bs = 1.5;
htu=0.5
n_array = (0:(Nt-1)).';

% Steering vectors matching Eq. (6) in paper
hf = 0.8 * exp(1j * pi * sind(45) * n_array).';   % Tag direction
hu = 0.8 * exp(1j * pi * sind(110) * n_array).'; % UE direction (126 deg)
norm_hb_sq = (0.8)^2 * Nr;                        % ||hb||^2

Kmax = 20;   % Total outer FP/AO iterations

% Settings: [PT_dBm, gamma_tth_dB, gamma_apth_dB]
settings = [ 0, 15, 12;
             0, 12, 10;
             5, 15, 12;
             5, 12, 10 ];

figure('Name', 'Algorithm 3 Convergence (Outer FP Loop)', 'Color', 'w');
hold on;

colors  = {'r', 'b', 'k', 'm'};
markers = {'o', 's', '^', 'd'};
legends = cell(size(settings,1), 1);

for s = 1:size(settings, 1)
    % Convert transmit power PT from dBm to Watts
    PT = 10^((settings(s,1) - 30)/10); 
    gamma_tth  = 10^(settings(s,2)/10);
    gamma_apth = 10^(settings(s,3)/10);
    
    fprintf('Running setting %d: PT=%d dBm, gamma_tth=%d dB, gamma_apth=%d dB\n', ...
        s, settings(s,1), settings(s,2), settings(s,3));
        
    [~, ~, ~, rate_history] = runStage3Alg(hu, hf, norm_hb_sq, PT, ...
        gamma_tth, gamma_apth, sigma_t2, sigma_ap2, sigma_u2, alpha_bs, htu, Nt, Kmax);
        
    fprintf('  rate range = [%.4f, %.4f] bps/Hz over %d outer iterations\n', ...
        min(rate_history), max(rate_history), Kmax);
        
    % Plot outer loop rate history from iteration 0 to Kmax
    plot(0:Kmax, rate_history, ['-' markers{s}], 'Color', colors{s}, ...
        'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', colors{s});
        
    legends{s} = sprintf('P_T = %d dBm, \\gamma_{tth} = %d dB, \\gamma_{apth} = %d dB', ...
        settings(s,1), settings(s,2), settings(s,3));
end

grid on; box on;
xlim([0 Kmax]);
xticks(0:5:Kmax);
ylim([4.8 5.4]);
xlabel('Number of Outer Iteration', 'FontSize', 12);
ylabel('Rate (bps/Hz)', 'FontSize', 12);
legend(legends, 'Location', 'southeast', 'FontSize', 9);
title('Convergence of Algorithm 3 (Outer FP Loop)');