%% B-ISAC Novelty Stage 2: NTN/UAV Tag Estimation (P2 Monte Carlo) — v5
% CHANGES FROM v4 (Aug 22 2026, fourth diagnostic round):
%   control_test_Fig6a_reproduction.m CONFIRMED the CVX logic is correct:
%   it reproduces the paper's monotonically increasing Fig. 6a shape, with
%   iso-gap values of 0.27-1.96 (27%-196% relative deviation from
%   isotropic). Compare that to the NTN v3/v4 sweeps, where iso-gap never
%   exceeded ~0.0005 (0.05%) -- roughly 1000x smaller. This confirms the
%   NTN sweep never reached the regime where the channel actually matters;
%   it was never a code bug.
%
%   Target ratio computed directly from the control test:
%     ||h_u||^2 * Pt / sigma_u2 ~= 50 dB   (control: 0.64*16 * 1 / 1e-4)
%     ||h_f||^2 * Pt / sigma_t2 ~= 52 dB   (control: 16 * 1 / 1e-4)
%   For the NTN channel at ~70-110 m range, 3D FSPL + Rician LoS weighting
%   gives a channel power gain of roughly -67 dB (vs. the control's ~-10
%   dB), so matching a ~50 dB ratio with noise at -100 dBm requires:
%     Pt_dBm ~= 50 - (-67) + (-100) ~= 17 dBm
%   This version sweeps a fine window CENTERED THERE (0 to 30 dBm, 1 dB
%   steps) instead of the -40 to -15 dBm window v4 searched, and prints
%   the actual ratio in dB directly alongside the ~50 dB target so you
%   can see exactly how close each power level gets.
clear; clc;

%% 1. System Parameters
num_realizations = 30;
Nt = 16; Nr = 16;
S_W = 4; S_L = 4;

% Corrected window: centered near the computed target of ~17 dBm.
Pt_dBm_sweep = 0:1:30;

sigma_ap2 = 10^(-100/10);
sigma_t2  = 10^(-100/10);
sigma_u2  = 10^(-100/10);

alpha_eff = 1.0;
L = 10; % NOTE: still L=10 vs paper's L=2048 -- fix separately, see Section 5.7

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

altitudes = [50, 100];
avg_J_LS_results   = zeros(length(altitudes), length(Pt_dBm_sweep));
avg_isogap_results = zeros(length(altitudes), length(Pt_dBm_sweep));

TARGET_RATIO_DB = 50; % from the control test

%% 2. Monte Carlo Simulation Loop
for alt_idx = 1:length(altitudes)
    H = altitudes(alt_idx);
    pos_AP = [0, 0, H];

    fprintf('\n==================================================\n');
    fprintf('Testing AP Altitude: %d meters (target ratio ~%.0f dB)\n', H, TARGET_RATIO_DB);

    for p_idx = 1:length(Pt_dBm_sweep)
        Pt = 10^(Pt_dBm_sweep(p_idx)/10);
        current_J_LS_array = zeros(num_realizations, 1);
        current_isogap_array = zeros(num_realizations, 1);
        hu2_samples = zeros(num_realizations,1);

        for i = 1:num_realizations
            [h_f, h_b, h_u, h_tu] = generate_NTN_channel(pos_AP, pos_Tag, pos_UE, lambda, d, K_linear, S_W, S_L);
            U = h_u * h_u';
            F = h_f * h_f';
            htu_power = norm(h_tu)^2;
            hu2_samples(i) = norm(h_u)^2;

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
                Rx_val = Rx + 1e-8 * eye(Nt);
                scalar_multiplier = (Nr * (sigma_ap2 + alpha_eff * norm(h_b)^2 * sigma_t2)) / (alpha_eff * L);
                current_J_LS_array(i) = scalar_multiplier * real(trace(inv(Rx_val)));
                iso_ref = (Pt/Nt) * eye(Nt);
                current_isogap_array(i) = norm(Rx_val - iso_ref, 'fro') / norm(iso_ref, 'fro');
            else
                current_J_LS_array(i) = NaN;
                current_isogap_array(i) = NaN;
            end
        end

        avg_J_LS_results(alt_idx, p_idx)   = mean(current_J_LS_array(~isnan(current_J_LS_array)));
        avg_isogap_results(alt_idx, p_idx) = mean(current_isogap_array(~isnan(current_isogap_array)));

        ratio_dB = 10*log10(mean(hu2_samples)) + Pt_dBm_sweep(p_idx) - (-100);
        fprintf('  Pt %3d dBm -> J_LS: %e | iso-gap: %.5f | ratio ||h_u||^2*Pt/sig_u2: %.1f dB (target ~%.0f dB)\n', ...
            Pt_dBm_sweep(p_idx), avg_J_LS_results(alt_idx, p_idx), avg_isogap_results(alt_idx, p_idx), ratio_dB, TARGET_RATIO_DB);
    end
end

%% 3. Plotting
figure('Name', 'NTN B-ISAC: P2 Power Impact (v5, corrected window)', 'Color', 'w');
semilogy(Pt_dBm_sweep, avg_J_LS_results(1, :), '-ob', 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'b'); hold on;
semilogy(Pt_dBm_sweep, avg_J_LS_results(2, :), '-sr', 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', 'r');
grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Average Estimation Error (J_{LS})', 'FontWeight', 'bold');
title('Stage 2: LS Estimation Error vs. Transmit Power (v5, corrected window)', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);

figure('Name', 'NTN B-ISAC: Isotropic-Collapse (v5, corrected window)', 'Color', 'w');
plot(Pt_dBm_sweep, avg_isogap_results(1, :), '-ob', 'LineWidth', 2); hold on;
plot(Pt_dBm_sweep, avg_isogap_results(2, :), '-sr', 'LineWidth', 2);
grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Mean ||Rx - (Pt/Nt)I||_F / ||(Pt/Nt)I||_F', 'FontWeight', 'bold');
title('Diagnostic: Distance of Rx from Isotropic (v5, corrected window)', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);

fprintf('\nLook for iso-gap values approaching the 0.1-2.0 range seen in the\n');
fprintf('control test -- that is where J_LS should finally show real,\n');
fprintf('altitude-dependent movement instead of pure 1/Pt scaling.\n');