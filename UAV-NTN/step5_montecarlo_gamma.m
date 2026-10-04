%% step5_montecarlo_gamma.m  --  Step 5: J_LS vs UE SINR threshold (Fig. 6a analogue)
% Same validated pipeline as Step 4 (generate_NTN_channel_v2 + solve_P2_reduced,
% common random numbers, per-solve closed-form check), now sweeping gamma_uth
% at three fixed transmit powers, like the paper's Fig. 6 (top).
%
% PREDICTED binding range in gamma (mean channel):
%   binds above gamma_iso = Pt*||h_u||^2/(Nt*sigma^2), infeasible above gamma_max = Pt*||h_u||^2/sigma^2
%                  50 m              100 m
%   Pt = -8 dBm :  13 to 25 dB       9 to 21 dB
%   Pt = -5 dBm :  16 to 28 dB      12 to 24 dB
%   Pt = -2 dBm :  19 to 31 dB      15 to 27 dB
%  -> J_LS flat (isotropic) at low gamma, rising monotonically once gamma
%     passes gamma_iso, 100 m rising EARLIER than 50 m, curves ending where
%     the target becomes unachievable. Higher Pt pushes everything right.
%
% PASS: 0 solver failures, 0 feasibility disagreements, max |J/J_closed-1| < 1e-3,
%       J monotone non-decreasing in gamma, J(100 m) >= J(50 m), and the
%       rise/end points roughly matching the table above.
clear; clc;

%% Parameters
num_real = 30;
Nt = 16; Nr = 16; S_W = 4; S_L = 4;
L = 2048; alpha_eff = 1;
lambda = 3e8/3e9; d = lambda/2; K_lin = 10^(10/10);
s2 = 1e-10;
pos_Tag = [50,0,0]; pos_UE = [0,50,0];
altitudes = [50 100];
Pt_list  = [-8 -5 -2];             % dBm
g_dB     = 8:2:30;                 % gamma_uth sweep
nA = numel(altitudes); nP = numel(Pt_list); nG = numel(g_dB);

J_mc = nan(nA,nP,nG,num_real); J_cf = J_mc;
solver_fail = 0; feas_mismatch = 0; K0m = zeros(nA,1); gum = zeros(nA,1);

tic;
for a = 1:nA
    rng(2026);                     % same draws as Step 4
    ch = cell(num_real,1);
    for i = 1:num_real
        [hf,hb,hu,htu] = generate_NTN_channel_v2([0,0,altitudes(a)],pos_Tag,pos_UE,lambda,d,K_lin,S_W,S_L);
        ch{i} = struct('hf',hf,'hu',hu,'htu2',abs(htu)^2, ...
                       'K0', Nr*(s2 + alpha_eff*norm(hb)^2*s2)/(alpha_eff*L));
    end
    K0m(a) = mean(cellfun(@(c) c.K0, ch));
    gum(a) = mean(cellfun(@(c) norm(c.hu)^2, ch));

    for p = 1:nP
        Pt = 10^(Pt_list(p)/10);
        for k = 1:nG
            gam = 10^(g_dB(k)/10);
            for i = 1:num_real
                c = ch{i};
                [~, J] = solve_P2_reduced(c.hu, c.hf, c.htu2, Pt, gam, alpha_eff, s2, s2, c.K0);
                t = gam*(alpha_eff*c.htu2*s2 + s2);  q = t/norm(c.hu)^2;
                if q >= Pt,        Jc = NaN;
                elseif q <= Pt/Nt, Jc = c.K0*Nt^2/Pt;
                else,              Jc = c.K0*((Nt-1)^2/(Pt-q) + 1/q);
                end
                J_mc(a,p,k,i) = J;  J_cf(a,p,k,i) = Jc;
                if isnan(J) ~= isnan(Jc)
                    if isnan(J) && ~isnan(Jc), solver_fail = solver_fail + 1;
                    else, feas_mismatch = feas_mismatch + 1; end
                end
            end
        end
        fprintf('H=%3d m  Pt=%+3d dBm done (%.1f min elapsed)\n', altitudes(a), Pt_list(p), toc/60);
    end
end

%% Aggregate
frac  = mean(~isnan(J_cf), 4);
Jmean = mean(J_mc, 4);  Jmean(frac < 1) = NaN;
Jcfm  = mean(J_cf, 4);  Jcfm(frac < 1)  = NaN;
both  = ~isnan(J_mc) & ~isnan(J_cf);
relerr = abs(J_mc(both)./J_cf(both) - 1);

mono = true; order = true;
for a = 1:nA, for p = 1:nP
    v = squeeze(Jmean(a,p,:)); v = v(~isnan(v));
    if any(diff(v) < -1e-9*max(v)), mono = false; end
end, end
for p = 1:nP, for k = 1:nG
    if ~isnan(Jmean(1,p,k)) && ~isnan(Jmean(2,p,k)) && Jmean(2,p,k) < Jmean(1,p,k)*(1-1e-6)
        order = false;
    end
end, end

fprintf('\n================ STEP 5 SUMMARY ================\n');
for a = 1:nA, for p = 1:nP
    Pt = 10^(Pt_list(p)/10);
    fprintf('H=%3d m Pt=%+3d dBm: predicted binding %.1f to %.1f dB | last fully feasible gamma = %d dB\n', ...
        altitudes(a), Pt_list(p), 10*log10(Pt*gum(a)/(Nt*s2)), 10*log10(Pt*gum(a)/s2), ...
        max([g_dB(squeeze(frac(a,p,:))==1), -Inf]));
end, end
fprintf('Solver failures on feasible problems : %d\n', solver_fail);
fprintf('Feasibility disagreements            : %d\n', feas_mismatch);
fprintf('Max |J_mc/J_closed - 1|              : %.2e (over %d solves)\n', max(relerr), numel(relerr));
fprintf('J monotone in gamma (all curves)     : %d\n', mono);
fprintf('J(100 m) >= J(50 m) everywhere       : %d\n', order);
pass = solver_fail==0 && feas_mismatch==0 && max(relerr) < 1e-3 && mono && order;
if pass, fprintf('\n===== STEP 5 PASSED =====\n');
else,    fprintf('\n===== STEP 5 FAILED -- stop and send this output =====\n'); end

%% Plots
figure('Name','Step 5: J_LS vs gamma','Color','w','Position',[100 100 700 650]);
col = {'b','r'}; ls = {'-','--',':'}; mk = {'o','s'};
subplot(2,1,1);
for p = 1:nP, for a = 1:nA
    semilogy(g_dB, squeeze(Jmean(a,p,:)), [ls{p} col{a} mk{a}], 'LineWidth', 1.5, ...
             'MarkerFaceColor', col{a}, 'DisplayName', sprintf('%d m, P_T = %d dBm', altitudes(a), Pt_list(p)));
    hold on;
end, end
grid on; ylabel('J_{LS}','FontWeight','bold'); legend('Location','northwest','FontSize',8);
title('J_{LS} vs UE SINR threshold (NTN, validated Monte Carlo)','FontWeight','bold');

subplot(2,1,2);
for p = 1:nP, for a = 1:nA
    Jiso = K0m(a)*Nt^2/10^(Pt_list(p)/10);
    plot(g_dB, squeeze(Jmean(a,p,:))/Jiso, [ls{p} col{a} mk{a}], 'LineWidth', 1.5, ...
         'MarkerFaceColor', col{a}, 'DisplayName', sprintf('%d m, P_T = %d dBm', altitudes(a), Pt_list(p)));
    hold on;
end, end
yline(1,'--k','HandleVisibility','off'); grid on;
xlabel('UE SINR Threshold \gamma_{uth} (dB)','FontWeight','bold');
ylabel('J_{LS} / J_{iso}','FontWeight','bold'); legend('Location','northwest','FontSize',8);
title('Estimation penalty vs SINR threshold','FontWeight','bold');

save(fullfile('results','step5_results.mat'),'g_dB','Pt_list','altitudes','J_mc','J_cf','frac','K0m','gum');