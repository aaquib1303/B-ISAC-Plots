%% step2_control_retest.m  --  Step 2: re-run the Fig. 6a control through solve_P2_reduced
% PASS: all 11 gamma points valid (incl. 18 and 30 dB), J monotonically
%       increasing, values close to the Python reference below, residuals
%       >= -1e-2, AND the NTN regression reproduces J_closed = 2.0973e-07.
% STOP: any invalid point, non-monotone J, or regression mismatch > 1%.
clear; clc;

%% Part A: control test, paper-exact terrestrial parameters (Sec. IV-B)
Nt = 16; Nr = 16; L = 2048; Pt = 1;              % 0 dBm
sigma2 = 1e-4;                                   % -40 dBm, all three
alpha_eff = 1; htu_power = 0.5^2;
steer = @(th) exp(1i*pi*sin(th)*(0:Nt-1)');
h_u = 0.8*steer(126*pi/180);  h_f = steer(45*pi/180);
K0  = Nr*(sigma2 + alpha_eff*1*sigma2)/(alpha_eff*L);   % ||h_b||^2 = 1, as before

g_dB  = 10:2:30;
J_ref = containers.Map({10,14,18,20,24,28,30}, ...   % from independent Python/Clarabel run
        {4.256e-4,4.790e-4,5.807e-4,6.606e-4,9.207e-4,1.430e-3,1.861e-3});
J = nan(size(g_dB));
fprintf('%6s %12s %12s %10s %10s  %-18s %s\n','gamma','J_LS','Python ref','resid','iso-gap','status','attempt/solver');
for k = 1:numel(g_dB)
    [~, J(k), info] = solve_P2_reduced(h_u, h_f, htu_power, Pt, 10^(g_dB(k)/10), ...
                                       alpha_eff, sigma2, sigma2, K0);
    if isKey(J_ref, g_dB(k)), r = sprintf('%12.4e', J_ref(g_dB(k))); else, r = sprintf('%12s','-'); end
    if isfield(info,'attempt'), at = sprintf('%d/%s', info.attempt, info.solver); else, at = '-'; end
    fprintf('%4d dB %12.4e %s %+10.1e %10.3f  %-18s %s\n', g_dB(k), J(k), r, info.resid, info.isogap, info.status, at);
end
fprintf('\nAll points valid: %d | Monotone increasing: %d\n', all(~isnan(J)), all(diff(J) > 0));

figure('Color','w');
semilogy(g_dB, J, '-ok', 'LineWidth', 2, 'MarkerFaceColor', 'k'); grid on;
xlabel('UE SINR Threshold \gamma_{uth} (dB)','FontWeight','bold'); ylabel('J_{LS}','FontWeight','bold');
title('Step 2: Control re-test with robust reduced solver','FontWeight','bold'); set(gca,'FontSize',12);

%% Part B: regression -- same NTN point as p2_scaling_check.m
lambda = 0.1; d = lambda/2;
[hf2, hb2, hu2, htu2] = generate_NTN_channel([0,0,100],[50,0,0],[0,50,0], lambda, d, 1e12, 4, 4);
K0n = 16*(1e-10 + norm(hb2)^2*1e-10)/10;
[~, Jn, infon] = solve_P2_reduced(hu2, hf2, norm(htu2)^2, 10^(-6/10), 10^1.8, 1, 1e-10, 1e-10, K0n);
fprintf('\nNTN regression: J = %.4e (expect 2.0973e-07), ratio = %.4f, resid = %+.1e, status = %s\n', ...
        Jn, Jn/2.0973e-7, infon.resid, infon.status);