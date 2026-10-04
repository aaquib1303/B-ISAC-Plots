%% step3_generator_check.m  --  Step 3: verify generate_NTN_channel_v2 changes
% Each fix has a predicted effect; PASS only if ALL four checks pass.
%  C1  Channel norms ||h_u||^2, ||h_f||^2, ||h_b||^2 unchanged v1 -> v2 (ratio 1.0000)
%  C2  |h_tu|^2 drops by exactly 16x (-12.04 dB)
%  C3  Broadside: user directly below AP -> v2 LoS phases all equal (~0 rad spread)
%  C4  Regression with L = 2048: J = 1.0241e-09 (= 2.0973e-07 * 10/2048)
% Informational: UE-tag spatial correlation |h_u'h_f|/(||h_u|| ||h_f||)
%  expected v1/v2 = 0.0723/0.0723 at 50 m (45 deg: sin=cos, so identical),
%                   0.0244/0.0159 at 100 m.
clear; clc; rng(1);
lambda = 0.1; d = lambda/2; S_W = 4; S_L = 4; Nt = 16; Nr = 16;
K_det = 1e12;                                  % LoS-only, deterministic
pos_Tag = [50,0,0]; pos_UE = [0,50,0];
pass = true;

fprintf('%6s | %-24s %-24s %-24s | %-22s | %s\n', 'H', '||h_u||^2 v2/v1', '||h_f||^2 v2/v1', ...
        '||h_b||^2 v2/v1', '|h_tu|^2 v2/v1 (dB)', 'corr(u,f) v1 / v2');
for H = [50 100]
    pos_AP = [0,0,H];
    [f1,b1,u1,t1] = generate_NTN_channel   (pos_AP,pos_Tag,pos_UE,lambda,d,K_det,S_W,S_L);
    [f2,b2,u2,t2] = generate_NTN_channel_v2(pos_AP,pos_Tag,pos_UE,lambda,d,K_det,S_W,S_L);
    ru = norm(u2)^2/norm(u1)^2; rf = norm(f2)^2/norm(f1)^2; rb = norm(b2)^2/norm(b1)^2;
    rt = 10*log10(abs(t2)^2/norm(t1)^2);
    c1 = abs(u1'*f1)/(norm(u1)*norm(f1));  c2 = abs(u2'*f2)/(norm(u2)*norm(f2));
    fprintf('%4d m | %-24.6f %-24.6f %-24.6f | %-22.2f | %.4f / %.4f\n', H, ru, rf, rb, rt, c1, c2);
    if any(abs([ru rf rb]-1) > 1e-4), pass = false; fprintf('   C1 FAIL\n'); end
    if abs(rt - (-10*log10(16))) > 0.01, pass = false; fprintf('   C2 FAIL\n'); end
    if ~isscalar(t2), pass = false; fprintf('   h_tu not scalar: FAIL\n'); end
end

%% C3: broadside check -- user directly below the AP
[~,~,u_bs2] = generate_NTN_channel_v2([0,0,100],pos_Tag,[0,0,0],lambda,d,K_det,S_W,S_L);
[~,~,u_bs1] = generate_NTN_channel   ([0,0,100],pos_Tag,[0,0,0],lambda,d,K_det,S_W,S_L);
spread = @(h) max(abs(angle(h/h(1))));
fprintf('\nC3 broadside phase spread: v2 = %.2e rad (expect ~0) | v1 = %.2f rad (v1 bug)\n', ...
        spread(u_bs2), spread(u_bs1));
if spread(u_bs2) > 1e-3, pass = false; fprintf('   C3 FAIL\n'); end

%% C4: regression through the validated solver, now with L = 2048
L = 2048; alpha_eff = 1; s2 = 1e-10; gam = 10^1.8; Pt = 10^(-6/10);
[f2,b2,u2,t2] = generate_NTN_channel_v2([0,0,100],pos_Tag,pos_UE,lambda,d,K_det,S_W,S_L);
K0 = Nr*(s2 + alpha_eff*norm(b2)^2*s2)/(alpha_eff*L);
[~, J, info] = solve_P2_reduced(u2, f2, abs(t2)^2, Pt, gam, alpha_eff, s2, s2, K0);
fprintf('C4 regression (L=2048): J = %.4e (expect 1.0241e-09), ratio = %.4f, resid = %+.1e, %s\n', ...
        J, J/1.0241e-9, info.resid, info.status);
fprintf('   tag-interference / UE-signal = %.1f dB (expect about -60.9 dB)\n', ...
        10*log10(gam*alpha_eff*abs(t2)^2*norm(f2)^2/norm(u2)^2));
if abs(J/1.0241e-9 - 1) > 1e-2, pass = false; fprintf('   C4 FAIL\n'); end

fprintf('\n===== STEP 3 %s =====\n', ternary(pass,'PASSED','FAILED -- stop and send output'));
function s = ternary(c,a,b), if c, s = a; else, s = b; end, end