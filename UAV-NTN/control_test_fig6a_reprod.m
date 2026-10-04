%% CONTROL TEST: Reproduce paper's Fig. 6a EXACTLY (terrestrial, no NTN)
% Purpose: v5 (gamma_uth sweep) showed FLAT J_LS vs gamma_uth at every
% power level tested -- this directly contradicts the paper's own Fig 6a,
% which shows J_LS increasing monotonically with gamma_uth. Before
% chasing NTN parameter scaling any further, isolate whether the CVX
% logic itself (as currently written in the Monte Carlo scripts) can
% even reproduce the paper's own validated terrestrial result when fed
% the paper's EXACT numbers. No altitude, no Monte Carlo -- deterministic,
% single realization, matching Sec. IV-B of arXiv:2407.19235v2 exactly.
%
% Paper parameters (Sec. IV-B, Fig. 5/6):
%   Nt = Nr = 16, L = 2048
%   Pt = 0 dBm
%   sigma_ap2 = sigma_t2 = sigma_u2 = -40 dBm
%   theta_u = 126 deg, alpha_u = 0.8  ->  h_u = alpha_u * a(theta_u)
%   theta_max = 45 deg               ->  h_f = a(theta_max)  (NOTE: no
%     separate fading coefficient on h_f in the paper -- unlike h_u)
%   h_tu = h_tu_max = 0.5
%   gamma_uth swept (paper's Fig 6a x-axis)
%
% EXPECTED RESULT if the CVX logic is correct: J_LS should increase
% monotonically as gamma_uth increases, matching Fig. 6a's shape.
% If this control ALSO comes out flat, the bug is in the CVX
% formulation/code itself (not the NTN parameter regime), and the next
% step is a line-by-line diff against fig6a_updated.m (the script that
% WAS already validated against this exact figure).
clear; clc;

Nt = 16; Nr = 16;
L = 2048;                      % paper's actual L, not the NTN scripts' L=10
Pt = 10^(0/10);                % 0 dBm
sigma_ap2 = 10^(-40/10);
sigma_t2  = 10^(-40/10);
sigma_u2  = 10^(-40/10);
alpha_eff = 1.0;

theta_u   = 126 * pi/180;
alpha_u   = 0.8;
theta_max = 45  * pi/180;
htu_max   = 0.5;

% Steering vector a(theta) as defined in the paper (Eq. after (5)):
% a(theta) = [1, e^{j*pi*sin(theta)}, ..., e^{(Nt-1)*j*pi*sin(theta)}]
steer = @(theta, N) exp(1i*pi*sin(theta)*(0:N-1)');

h_u = alpha_u * steer(theta_u, Nt);      % AP -> UE channel (row vector convention flattened to column here)
h_f = steer(theta_max, Nt);              % AP -> Tag channel (no extra fading coeff, per paper)
htu_power = htu_max^2;                   % |h_tu|^2

U = h_u * h_u';
F = h_f * h_f';

gamma_uth_dB_sweep = 10:2:30;
J_LS_control = zeros(size(gamma_uth_dB_sweep));

fprintf('CONTROL TEST: paper-exact terrestrial parameters, Pt=0dBm, noise=-40dBm\n');
fprintf('If this is flat too, the bug is in the CVX code, not NTN scaling.\n\n');

for k = 1:length(gamma_uth_dB_sweep)
    gamma_uth = 10^(gamma_uth_dB_sweep(k)/10);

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
        h_b_dummy_norm2 = 1; % not used for h_b-dependence check here; use paper's scalar form directly
        scalar_multiplier = (Nr * (sigma_ap2 + alpha_eff * h_b_dummy_norm2 * sigma_t2)) / (alpha_eff * L);
        Rx_val = Rx + 1e-8*eye(Nt);
        J_LS_control(k) = scalar_multiplier * real(trace(inv(Rx_val)));
        iso_ref = (Pt/Nt)*eye(Nt);
        iso_gap = norm(Rx_val - iso_ref,'fro')/norm(iso_ref,'fro');
        fprintf('  gamma_uth = %2d dB -> J_LS = %e | iso-gap = %.5f | cvx_status = %s\n', ...
            gamma_uth_dB_sweep(k), J_LS_control(k), iso_gap, cvx_status);
    else
        J_LS_control(k) = NaN;
        fprintf('  gamma_uth = %2d dB -> INFEASIBLE\n', gamma_uth_dB_sweep(k));
    end
end

figure('Name','Control Test: Fig 6a Reproduction','Color','w');
semilogy(gamma_uth_dB_sweep, J_LS_control, '-ok', 'LineWidth', 2, 'MarkerFaceColor','k');
grid on;
xlabel('UE SINR Threshold \gamma_{uth} (dB)', 'FontWeight','bold');
ylabel('J_{LS}', 'FontWeight','bold');
title('Control: Reproducing Paper Fig. 6a (terrestrial, exact paper params)', 'FontWeight','bold');
set(gca,'FontSize',12);

fprintf('\nCompare the shape of this curve to Fig. 6a in the paper (monotonically\n');
fprintf('increasing). If it matches: the CVX logic is fine, and the flatness seen\n');
fprintf('in the NTN v5 sweep is purely a parameter-scaling issue (Sec 5.6/5.7).\n');
fprintf('If it does NOT match (flat here too): diff this cvx_begin block directly\n');
fprintf('against fig6a_updated.m line by line -- something likely changed when the\n');
fprintf('Monte Carlo scripts were written, even though the terrestrial baseline itself\n');
fprintf('was validated separately.\n');