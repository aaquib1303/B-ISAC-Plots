%% p2_scaling_check.m  --  ONE decisive experiment for the P2 NTN diagnostic
% Question: does CVX actually ENFORCE the UE SINR constraint at the NTN data
% scale (coefficients ~1e-7, right-hand side ~1e-9), or does it ignore it?
%
% Method: one deterministic channel (LoS-only), one power point inside the
% predicted binding window, solved two ways -- (A) the exact raw block from
% the Monte Carlo scripts, (B) the same problem rescaled to O(1) numbers --
% and both compared against the CLOSED-FORM optimum, which needs no solver.
%
% PASS (numerical-scaling diagnosis confirmed):
%   (B) J within ~1% of J_closed, iso-gap ~1, residual >= ~0
%   (A) J ~= J_iso (isotropic), iso-gap ~0, residual clearly NEGATIVE
% STOP AND RECONSIDER: if (B) also disagrees with J_closed.
clear; clc; rng(1);

Nt = 16; Nr = 16; S_W = 4; S_L = 4; L = 10; alpha_eff = 1;
f_c = 3e9; lambda = 3e8/f_c; d = lambda/2;
sigma_ap2 = 1e-10; sigma_t2 = 1e-10; sigma_u2 = 1e-10;
gamma_uth = 10^(18/10);
K_det = 1e12;                      % effectively LoS-only -> deterministic
pos_AP = [0,0,100]; pos_Tag = [50,0,0]; pos_UE = [0,50,0];
Pt_dBm = -6; Pt = 10^(Pt_dBm/10);  % inside predicted binding window for H=100 m

[h_f, h_b, h_u, h_tu] = generate_NTN_channel(pos_AP, pos_Tag, pos_UE, lambda, d, K_det, S_W, S_L);
U = h_u*h_u';  F = h_f*h_f';
htu_power = norm(h_tu)^2;          % kept as in current code for this test
K0 = Nr*(sigma_ap2 + alpha_eff*norm(h_b)^2*sigma_t2)/(alpha_eff*L);
t  = gamma_uth*(alpha_eff*htu_power*sigma_t2 + sigma_u2);   % constant RHS

%% Closed-form optimum (tag-interference term neglected -- its size is printed)
% Constraint reduces to  h_u'*Rx*h_u >= t  (+ negligible tag term), so
% Rx* = q*uu' + (Pt-q)/(Nt-1)*(I-uu'),  q = t/||h_u||^2, when Pt/Nt < q < Pt.
g = real(h_u'*h_u);  q = t/g;
fprintf('Tag-interference / UE-signal ratio: %.1f dB (negligible if << 0 dB)\n', ...
    10*log10(gamma_uth*alpha_eff*htu_power*norm(h_f)^2/g));
fprintf('Binding window: %.1f dBm (infeasible below) to %.1f dBm (isotropic above)\n', ...
    10*log10(q), 10*log10(Nt*q));
if q >= Pt,         J_cf = NaN;
elseif q <= Pt/Nt,  J_cf = K0*Nt^2/Pt;
else,               J_cf = K0*((Nt-1)^2/(Pt-q) + 1/q);
end
J_iso = K0*Nt^2/Pt;

%% (A) RAW block -- identical to the Monte Carlo scripts
cvx_begin sdp quiet
    variable Rx(Nt,Nt) hermitian semidefinite
    variable Wu(Nt,Nt) hermitian semidefinite
    variable Wt(Nt,Nt) hermitian semidefinite
    minimize( trace_inv(Rx + 1e-8*eye(Nt)) )
    subject to
        real(trace(Rx)) <= Pt;
        Rx - Wu - Wt >= 0;
        real(trace(U*Wu)) - gamma_uth*real(trace(U*(Rx-Wu))) ...
            - gamma_uth*alpha_eff*htu_power*real(trace(F*Rx)) - t >= 0;
cvx_end
statA = cvx_status; RxA = Rx; WuA = Wu;

%% (B) NORMALIZED block: Rx = Pt*Rb, constraint divided by t -> O(1) data
Un = (Pt/t)*U;  Fn = (Pt/t)*F;
cvx_begin sdp quiet
    variable Rb(Nt,Nt) hermitian semidefinite
    variable Wub(Nt,Nt) hermitian semidefinite
    variable Wtb(Nt,Nt) hermitian semidefinite
    minimize( trace_inv(Rb) )
    subject to
        real(trace(Rb)) <= 1;
        Rb - Wub - Wtb >= 0;
        real(trace(Un*Wub)) - gamma_uth*real(trace(Un*(Rb-Wub))) ...
            - gamma_uth*alpha_eff*htu_power*real(trace(Fn*Rb)) >= 1;
cvx_end
statB = cvx_status; RxB = Pt*Rb; WuB = Pt*Wub;

%% Evaluate BOTH in physical units, from numeric matrices (not CVX expressions)
resid  = @(R,W) (real(h_u'*W*h_u)*(1+gamma_uth) - gamma_uth*real(h_u'*R*h_u) ...
                 - gamma_uth*alpha_eff*htu_power*real(h_f'*R*h_f) - t)/t;  % relative
isogap = @(R) norm(R-(Pt/Nt)*eye(Nt),'fro')/norm((Pt/Nt)*eye(Nt),'fro');
Jof    = @(R) K0*real(trace(inv(R)));

fprintf('\nReference:  J_closed = %.4e   J_iso = %.4e\n', J_cf, J_iso);
fprintf('(A) RAW : status=%-18s J=%.4e  J/J_closed=%.3f  iso-gap=%.4f  rel.SINR residual=%+.3e\n', ...
    statA, Jof(RxA), Jof(RxA)/J_cf, isogap(RxA), resid(RxA,WuA));
fprintf('(B) NORM: status=%-18s J=%.4e  J/J_closed=%.3f  iso-gap=%.4f  rel.SINR residual=%+.3e\n', ...
    statB, Jof(RxB), Jof(RxB)/J_cf, isogap(RxB), resid(RxB,WuB));
fprintf('\nA negative relative residual means the physical SINR constraint is VIOLATED\n');
fprintf('(e.g. -1.0 means the UE gets none of its required SINR margin).\n');