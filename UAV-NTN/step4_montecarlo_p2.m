%% step4_montecarlo_P2.m  --  Step 4: validated NTN Monte Carlo, J_LS vs transmit power
% Uses generate_NTN_channel_v2 + solve_P2_reduced (both verified in Steps 1-3).
% Every single solve is compared against the closed-form optimum.
%
% DESIGN CHOICES
%  - Common random numbers: channels are drawn ONCE per altitude and reused at
%    every power level; the same seed is used at both altitudes, so the only
%    difference between the two curves is the geometry (pathloss/angles).
%  - A power point is plotted only if ALL realizations are feasible there
%    (otherwise the mean is biased by whichever realizations survive).
%    The feasible fraction is plotted separately.
%
% PREDICTED (mean channel, gamma = 18 dB, noise -100 dBm):
%   binding window  H=50 m : -15.1 to -3.0 dBm    H=100 m: -11.1 to +1.0 dBm
%   J/J_iso approx  @-10 dBm: 1.29 (50 m) vs 3.96 (100 m)
%                   @ -6 dBm: 1.04 (50 m) vs 1.29 (100 m)
%                   @  0 dBm: 1.00 (50 m) vs 1.00 (100 m)
%   ABOVE the windows both curves are the SAME line K0*Nt^2/Pt. That is
%   correct, not a bug: K0 is set by sigma_ap^2, which does not depend on
%   altitude. Altitude only matters where the UE constraint binds.
%
% PASS: 0 solver failures on feasible problems, 100% feasibility agreement
%       with the closed form, max |J/J_closed - 1| < 1e-3, J(100 m) >= J(50 m)
%       at every power, and J/J_iso roughly matching the predictions above.
clear; clc;

%% Parameters
num_real = 30;                     % set to 10 for a quick first pass
Nt = 16; Nr = 16; S_W = 4; S_L = 4;
L = 2048; alpha_eff = 1;
lambda = 3e8/3e9; d = lambda/2; K_lin = 10^(10/10);
s2 = 1e-10;                        % sigma_ap^2 = sigma_t^2 = sigma_u^2 = -100 dBm
gam = 10^(18/10);
pos_Tag = [50,0,0]; pos_UE = [0,50,0];
altitudes = [50 100];
Pt_dBm = -16:1:6;
nA = numel(altitudes); nP = numel(Pt_dBm);

J_mc = nan(nA,nP,num_real); J_cf = J_mc; resid = J_mc; isog = J_mc;
solver_fail = zeros(nA,nP);        % solver invalid although closed form says feasible
feas_mismatch = zeros(nA,nP);      % solver and closed form disagree on feasibility
K0m = zeros(nA,1); gum = zeros(nA,1);

tic;
for a = 1:nA
    H = altitudes(a);
    rng(2026);                     % identical random draws at both altitudes
    ch = cell(num_real,1);
    for i = 1:num_real
        [hf,hb,hu,htu] = generate_NTN_channel_v2([0,0,H],pos_Tag,pos_UE,lambda,d,K_lin,S_W,S_L);
        ch{i} = struct('hf',hf,'hb',hb,'hu',hu,'htu2',abs(htu)^2, ...
                       'K0', Nr*(s2 + alpha_eff*norm(hb)^2*s2)/(alpha_eff*L));
    end
    K0m(a) = mean(cellfun(@(c) c.K0, ch));
    gum(a) = mean(cellfun(@(c) norm(c.hu)^2, ch));

    for p = 1:nP
        Pt = 10^(Pt_dBm(p)/10);
        for i = 1:num_real
            c = ch{i};
            [~, J, info] = solve_P2_reduced(c.hu, c.hf, c.htu2, Pt, gam, alpha_eff, s2, s2, c.K0);
            J_mc(a,p,i) = J; resid(a,p,i) = info.resid; isog(a,p,i) = info.isogap;

            % Closed form (tag term neglected; it is ~ -61 dB)
            t = gam*(alpha_eff*c.htu2*s2 + s2);  q = t/norm(c.hu)^2;
            if q >= Pt,        Jc = NaN;
            elseif q <= Pt/Nt, Jc = c.K0*Nt^2/Pt;
            else,              Jc = c.K0*((Nt-1)^2/(Pt-q) + 1/q);
            end
            J_cf(a,p,i) = Jc;

            if isnan(J) && ~isnan(Jc)
                if strcmp(info.status,'Infeasible (analytic)'), feas_mismatch(a,p) = feas_mismatch(a,p)+1;
                else, solver_fail(a,p) = solver_fail(a,p)+1; end
            elseif ~isnan(J) && isnan(Jc)
                feas_mismatch(a,p) = feas_mismatch(a,p)+1;
            end
        end
        if a == 1 && p == 1
            fprintf('First power point took %.1f s -> estimated total %.1f min\n', toc, toc*nA*nP/60);
        end
        fprintf('H=%3d m  Pt=%+3d dBm  feasible %2d/%d\n', H, Pt_dBm(p), ...
                sum(~isnan(J_cf(a,p,:))), num_real);
    end
end
fprintf('Total runtime: %.1f min\n', toc/60);

%% Aggregate
frac  = mean(~isnan(J_cf), 3);                       % feasible fraction (closed form)
Jmean = mean(J_mc, 3);  Jmean(frac < 1) = NaN;       % plot only fully feasible points
Jcfm  = mean(J_cf, 3);  Jcfm(frac < 1)  = NaN;
Jiso  = K0m*Nt^2 ./ (10.^(Pt_dBm/10));               % nA x nP
both  = ~isnan(J_mc) & ~isnan(J_cf);
relerr = abs(J_mc(both)./J_cf(both) - 1);

%% Verdict
fprintf('\n================ STEP 4 SUMMARY ================\n');
for a = 1:nA
    q = gam*s2/gum(a);
    fprintf('H=%3d m: predicted window %.1f to %.1f dBm (mean ||h_u||^2 = %.3e)\n', ...
            altitudes(a), 10*log10(q), 10*log10(Nt*q), gum(a));
end
fprintf('Solver failures on feasible problems : %d\n', sum(solver_fail(:)));
fprintf('Feasibility disagreements            : %d\n', sum(feas_mismatch(:)));
fprintf('Max |J_mc/J_closed - 1|              : %.2e  (over %d solves)\n', max(relerr), numel(relerr));
fprintf('Min SINR residual (valid solves)     : %+.1e\n', min(resid(~isnan(J_mc))));
ok_order = all(Jmean(2,:) >= Jmean(1,:)*(1-1e-6) | isnan(Jmean(1,:)) | isnan(Jmean(2,:)));
fprintf('J(100 m) >= J(50 m) at every power   : %d\n', ok_order);
fprintf('\n J/J_iso (mean over realizations):\n  Pt(dBm)   50 m    100 m\n');
for p = find(ismember(Pt_dBm, [-12 -10 -8 -6 -4 -2 0 2]))
    fprintf('  %+4d   %6.3f   %6.3f\n', Pt_dBm(p), Jmean(1,p)/Jiso(1,p), Jmean(2,p)/Jiso(2,p));
end
pass = sum(solver_fail(:))==0 && sum(feas_mismatch(:))==0 && max(relerr) < 1e-3 && ok_order;
if pass, fprintf('\n===== STEP 4 PASSED =====\n');
else,    fprintf('\n===== STEP 4 FAILED -- stop and send this output =====\n'); end

%% Plots
figure('Name','Step 4: NTN P2 Monte Carlo','Color','w','Position',[100 100 700 900]);
col = {'b','r'}; mk = {'o','s'};

subplot(3,1,1);
for a = 1:nA
    semilogy(Pt_dBm, Jmean(a,:), [col{a} mk{a}], 'MarkerFaceColor', col{a}, 'MarkerSize', 6); hold on;
    semilogy(Pt_dBm, Jcfm(a,:), ['-' col{a}], 'LineWidth', 1.5);
end
semilogy(Pt_dBm, Jiso(1,:), '--k', 'LineWidth', 1);
grid on; ylabel('J_{LS}','FontWeight','bold');
title('J_{LS} vs P_T (markers: CVX Monte Carlo, lines: closed form)','FontWeight','bold');
legend('50 m (MC)','50 m (closed)','100 m (MC)','100 m (closed)','Isotropic (no UE constraint)', ...
       'Location','northeast');

subplot(3,1,2);
for a = 1:nA
    plot(Pt_dBm, Jmean(a,:)./Jiso(a,:), ['-' col{a} mk{a}], 'LineWidth', 1.5, 'MarkerFaceColor', col{a}); hold on;
end
yline(1,'--k'); grid on; ylabel('J_{LS} / J_{iso}','FontWeight','bold');
title('Estimation penalty from the UE SINR constraint','FontWeight','bold');
legend('50 m','100 m','Location','northeast');

subplot(3,1,3);
for a = 1:nA
    plot(Pt_dBm, frac(a,:), ['-' col{a} mk{a}], 'LineWidth', 1.5, 'MarkerFaceColor', col{a}); hold on;
end
grid on; ylim([-0.05 1.05]); xlabel('Transmit Power P_T (dBm)','FontWeight','bold');
ylabel('Feasible fraction','FontWeight','bold');
title('Fraction of channel realizations where the UE SINR target is achievable','FontWeight','bold');
legend('50 m','100 m','Location','southeast');

save(fullfile('results','step4_results.mat'),'Pt_dBm','altitudes','J_mc','J_cf','resid','isog','frac','Jiso','K0m','gum');