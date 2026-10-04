%% B-ISAC Novelty Stage 2: NTN/UAV Tag Estimation (P2 Monte Carlo) — v3
% CHANGES FROM v2 (Aug 22 2026, second diagnostic round):
%   The v2 fix (wider power sweep) did NOT produce altitude-dependent
%   J_LS. Root cause: Wu and Wt never appear in the objective
%   (minimize trace_inv(Rx)) -- only Rx does. For fixed trace(Rx)<=Pt,
%   trace_inv(Rx) is minimized by the ISOTROPIC solution Rx=(Pt/Nt)*I.
%   Since Wu, Wt are free PSD variables that only appear in constraints,
%   CVX can always try Wu=Rx, Wt=0 first. If that satisfies the SINR
%   constraint (which it does across almost the whole v2 sweep, given
%   the very low -100 dBm noise floor), Rx NEVER leaves the isotropic
%   solution, so J_LS is altitude-blind regardless of power range.
%
%   This version:
%     1. Directly measures how far Rx is from the isotropic solution
%        (Rx_iso_gap) at every realization -- this either confirms or
%        refutes the isotropic-collapse hypothesis directly, rather than
%        inferring it from slack alone.
%     2. Extends the sweep much lower (-60 dBm) to find the point where
%        isotropic Rx actually becomes infeasible for one altitude
%        before the other.
%     3. Exposes gamma_uth_dB and the noise floor as easy knobs (see
%        comments below) to pull the infeasibility crossover into a more
%        realistic power range if -60 dBm turns out to still be "too
%        easy" for isotropic Rx.
clear; clc;

%% 1. System Parameters
num_realizations = 30;
Nt = 16; Nr = 16;
S_W = 4; S_L = 4;

% Much lower floor than v2, to actually find where isotropic Rx breaks.
Pt_dBm_sweep = -60:5:40;

sigma_ap2 = 10^(-100/10);
sigma_t2  = 10^(-100/10);
sigma_u2  = 10^(-100/10);
% --- KNOB: if isotropic Rx is still feasible everywhere even at -60 dBm,
% try raising the noise floor toward -90 or -80 dBm here, and/or raising
% gamma_uth_dB below. Both make it harder for isotropic Rx to "cheat".

alpha_eff = 1.0;
L = 10;
gamma_uth_dB = 18;
% --- KNOB: try 25-30 dB if -60 dBm sweep still shows no divergence.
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
avg_slack_results  = zeros(length(altitudes), length(Pt_dBm_sweep));
avg_isogap_results = zeros(length(altitudes), length(Pt_dBm_sweep)); % NEW
mean_hb2_per_alt   = zeros(length(altitudes), 1);

%% 2. Monte Carlo Simulation Loop
for alt_idx = 1:length(altitudes)
    H = altitudes(alt_idx);
    pos_AP = [0, 0, H];

    fprintf('\n==================================================\n');
    fprintf('Testing AP Altitude: %d meters\n', H);

    hb2_samples = zeros(num_realizations, 1);

    for p_idx = 1:length(Pt_dBm_sweep)
        Pt = 10^(Pt_dBm_sweep(p_idx)/10);
        current_J_LS_array = zeros(num_realizations, 1);
        current_slack_array = zeros(num_realizations, 1);
        current_isogap_array = zeros(num_realizations, 1); % NEW

        for i = 1:num_realizations
            [h_f, h_b, h_u, h_tu] = generate_NTN_channel(pos_AP, pos_Tag, pos_UE, lambda, d, K_linear, S_W, S_L);
            U = h_u * h_u';
            F = h_f * h_f';
            htu_power = norm(h_tu)^2;

            if p_idx == 1
                hb2_samples(i) = norm(h_b)^2;
            end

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

                slack_val = real(term1) - real(term2) - real(term3) - real(term4) - real(term5);
                current_slack_array(i) = slack_val;

                % NEW: how far is Rx from the isotropic solution (Pt/Nt)*I ?
                iso_ref = (Pt/Nt) * eye(Nt);
                current_isogap_array(i) = norm(Rx_val - iso_ref, 'fro') / norm(iso_ref, 'fro');
            else
                current_J_LS_array(i) = NaN;
                current_slack_array(i) = NaN;
                current_isogap_array(i) = NaN;
            end
        end

        avg_J_LS_results(alt_idx, p_idx)   = mean(current_J_LS_array(~isnan(current_J_LS_array)));
        avg_slack_results(alt_idx, p_idx)  = mean(current_slack_array(~isnan(current_slack_array)));
        avg_isogap_results(alt_idx, p_idx) = mean(current_isogap_array(~isnan(current_isogap_array)));

        fprintf('  Power %3d dBm -> Mean J_LS: %e | Slack: %e | Rx iso-gap: %.4f\n', ...
            Pt_dBm_sweep(p_idx), avg_J_LS_results(alt_idx, p_idx), ...
            avg_slack_results(alt_idx, p_idx), avg_isogap_results(alt_idx, p_idx));
    end

    mean_hb2_per_alt(alt_idx) = mean(hb2_samples);
end

%% 3. Sanity check
fprintf('\n==================================================\n');
fprintf('PATHLOSS SANITY CHECK:\n');
for alt_idx = 1:length(altitudes)
    fprintf('  Altitude %3d m -> mean ||h_b||^2 = %e\n', altitudes(alt_idx), mean_hb2_per_alt(alt_idx));
end
fprintf('\nISOTROPIC-COLLAPSE CHECK:\n');
fprintf('If Rx iso-gap is ~0 across most/all of the sweep for both altitudes,\n');
fprintf('Rx is defaulting to (Pt/Nt)*I regardless of channel -- this is why\n');
fprintf('J_LS is altitude-blind. Look for the LOWEST power where iso-gap\n');
fprintf('starts rising above ~0 -- that is where the channel starts to matter,\n');
fprintf('and where the two altitude curves should start to diverge.\n');

%% 4. Plotting
figure('Name', 'NTN B-ISAC: P2 Power Impact (v3)', 'Color', 'w');
semilogy(Pt_dBm_sweep, avg_J_LS_results(1, :), '-ob', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'b'); hold on;
semilogy(Pt_dBm_sweep, avg_J_LS_results(2, :), '-sr', 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'r');
grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Average Estimation Error (J_{LS})', 'FontWeight', 'bold');
title('Stage 2: LS Estimation Error vs. Transmit Power (v3, wide sweep)', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);

figure('Name', 'NTN B-ISAC: Constraint Slack Diagnostic (v3)', 'Color', 'w');
plot(Pt_dBm_sweep, avg_slack_results(1, :), '-ob', 'LineWidth', 2); hold on;
plot(Pt_dBm_sweep, avg_slack_results(2, :), '-sr', 'LineWidth', 2);
yline(0, '--k'); grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Mean SINR Constraint Slack', 'FontWeight', 'bold');
title('Diagnostic: Constraint Binding (~0) vs. Slack (>>0)', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);

figure('Name', 'NTN B-ISAC: Isotropic-Collapse Diagnostic (v3)', 'Color', 'w');
plot(Pt_dBm_sweep, avg_isogap_results(1, :), '-ob', 'LineWidth', 2); hold on;
plot(Pt_dBm_sweep, avg_isogap_results(2, :), '-sr', 'LineWidth', 2);
grid on;
xlabel('Transmit Power (dBm)', 'FontWeight', 'bold');
ylabel('Mean ||Rx - (Pt/Nt)I||_F / ||(Pt/Nt)I||_F', 'FontWeight', 'bold');
title('Diagnostic: Distance of Rx from the Isotropic Solution', 'FontWeight', 'bold');
legend('UAV Altitude = 50 m', 'UAV Altitude = 100 m', 'Location', 'northeast');
set(gca, 'FontSize', 12);