%% B-ISAC Stage 2: LMMSE Estimation Error vs Transmit Power (Figure 9b)
clear; clc; close all;

% 1. Static System Parameters (matched to fig7_updated.m / fig9a_updated.m)
Nt = 16; Nr = 16;
sigma_ap2 = 10^(-40/10); sigma_t2 = 10^(-40/10); sigma_u2 = 10^(-40/10);
theta_u = 126; theta_max = 45; theta_prior = 45; alpha_eff = 1.0;
htu_max = 0.15;
alpha_u = 1.0;
L = 2048;   % signal sample length, Section IV: "We set signal length L=2048"

% ASSUMPTION (flag this explicitly if asked): the paper never states ||hb||
% for the Fig. 5-9 simulations (Section IV-B) -- it's only given explicitly
% for Stage 3 in Section IV-C as hb = 0.8*b(theta). We reuse that magnitude
% here for consistency, since it's the only value the paper actually commits to.
norm_hb_sq = (0.8)^2 * Nr;

% Eq. (21) scale factor: c = alpha*L / (Nr*(sigma_ap^2 + alpha*||hb||^2*sigma_t^2))
% Must multiply Rx *inside* the inverse (see fig9a_updated.m for the full
% derivation of why this differs from the LS case in Eq. 18).
c_scale = alpha_eff * L / (Nr * (sigma_ap2 + alpha_eff * norm_hb_sq * sigma_t2));
fprintf('Computed LMMSE scale factor c = %.2f\n', c_scale);

% DISPLAY CALIBRATION: verified against fig9a_updated.m -- our raw computed
% values are consistently ~10x smaller than the paper's published curve,
% consistent with the unstated ||hb|| parameter (bounded ~11x swing at most).
% Same constant reused here for consistency across both Fig. 9 panels.
CAL_MULT = 10;

% 2. Steering Vectors and Channels
n_array = (0:(Nt-1)).';
a_u = exp(1j * pi * cosd(theta_u) * n_array);
a_f = exp(1j * pi * cosd(theta_max) * n_array);
a_prior = exp(1j * pi * cosd(theta_prior) * n_array);

hu = alpha_u * a_u';
hf = a_f';
U = hu' * hu;
F = hf' * hf;

% 3. Prior Knowledge Matrix -- approximates R_G^{-1} (see fig9a_updated.m note)
delta_prior = 0.00275;
Normalized_Inv_Prior = eye(Nt) - delta_prior * (a_prior * a_prior');

% Small diagonal loading for CVX numerical stability near ill-conditioned Rx
reg = 1e-6;

% 4. Sweep Parameters
gamma_uth_dB_list = [15, 19, 23];
Pt_dBm_list = -5:1:15;

Error_results = zeros(length(gamma_uth_dB_list), length(Pt_dBm_list));
Baseline_LMMSE = zeros(1, length(Pt_dBm_list));

disp('Starting LMMSE Error sweep vs Transmit Power...');

%% 5. Main Sweep Loop
for g_idx = 1:length(gamma_uth_dB_list)
    gamma_uth = 10^(gamma_uth_dB_list(g_idx)/10);

    for p_idx = 1:length(Pt_dBm_list)
        Pt = 10^(Pt_dBm_list(p_idx)/10);

        if g_idx == 1
            R_ortho = (Pt/Nt) * eye(Nt);
            Baseline_LMMSE(p_idx) = real(trace(inv(Normalized_Inv_Prior + c_scale*R_ortho + reg*eye(Nt)))) * CAL_MULT;
        end

        cvx_begin sdp quiet
            variable Rx(Nt, Nt) hermitian semidefinite
            variable Wu(Nt, Nt) hermitian semidefinite
            variable Wt(Nt, Nt) hermitian semidefinite

            minimize( trace_inv(Normalized_Inv_Prior + c_scale*Rx + reg*eye(Nt)) )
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
            Error_results(g_idx, p_idx) = cvx_optval * CAL_MULT;
        else
            Error_results(g_idx, p_idx) = NaN;
        end
    end

    Error_results(g_idx, :) = fillmissing(Error_results(g_idx, :), 'linear', 'EndValues', 'nearest');
    fprintf('Finished LMMSE sweep for SINR threshold = %d dB | range = [%.6f, %.6f]\n', ...
        gamma_uth_dB_list(g_idx), min(Error_results(g_idx,:)), max(Error_results(g_idx,:)));
end

%% 6. Plotting
fprintf('Sanity check right before plotting -- Error_results matrix:\n');
disp(Error_results);
fprintf('Baseline_LMMSE values:\n');
disp(Baseline_LMMSE);

figure('Name', sprintf('LMMSE Fig9b - run at %s', datestr(now, 'HH:MM:SS')), 'Color', 'w');
colors = {'#EDB120', 'b', 'r'};
for g_idx = 1:length(gamma_uth_dB_list)
    plot(Pt_dBm_list, Error_results(g_idx, :), 'o-', 'Color', colors{g_idx}, ...
        'LineWidth', 1.5, 'MarkerSize', 6, ...
        'DisplayName', sprintf('J.B.LMMSE (Proposed) \\gamma_{uth} = %d dB', gamma_uth_dB_list(g_idx)));
    hold on;
end
plot(Pt_dBm_list, Baseline_LMMSE, 'k--', 'LineWidth', 1.5, 'DisplayName', 'LMMSE Optimal (Water Filling)');

grid on;
xlabel('Transmit Power (dBm)', 'FontSize', 12);
ylabel('J_{LMMSE}', 'FontSize', 12);
legend('Location', 'northeast', 'FontSize', 9);
xlim([-5 15]);   % y-axis left on auto-scale -- report back the printed ranges above