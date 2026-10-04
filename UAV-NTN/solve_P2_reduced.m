function [Rx, J, info] = solve_P2_reduced(h_u, h_f, htu_power, Pt, gamma_uth, alpha_eff, sigma_t2, sigma_u2, K0)
% SOLVE_P2_REDUCED  Numerically robust solver for B-ISAC Problem (P2.1), LS estimation.
%
% EQUIVALENCE (write this into the report): W_u and W_t appear only in
% Rx - W_u - W_t >= 0 and in constraint (30). For any Rx, choosing W_u = Rx,
% W_t = 0 maximizes the left side of (30), which then becomes
%     h_u' Rx h_u - gamma*alpha*|h_tu|^2 * h_f' Rx h_f  >=  t,
%     t = gamma*(alpha*|h_tu|^2*sigma_t2 + sigma_u2).
% Since the objective depends only on Rx, (P2.1) and this reduced problem
% have the same optimal Rx and the same J_LS. (Rank-1 beamformers can later
% be recovered with Proposition 1 using W_u = Rx.)
%
% WHY: the original form subtracts two gamma-amplified terms to get a tiny t
% (cancellation), and at NTN scale all coefficients sit below solver
% tolerance. This version (a) removes the cancellation, (b) scales Rx by Pt
% and the constraint by the max achievable UE signal Pt*||h_u||^2, so all
% numbers are O(1) in every regime, (c) decides infeasibility analytically,
% and (d) validates the result against the ORIGINAL constraint (30).

    Nt = numel(h_u);
    c  = gamma_uth*alpha_eff*htu_power;
    t  = gamma_uth*(alpha_eff*htu_power*sigma_t2 + sigma_u2);
    S  = Pt*real(h_u'*h_u);

    info = struct('status','', 'resid',NaN, 'isogap',NaN, 'valid',false);

    % Analytic feasibility: best achievable LHS over tr(Rx)<=Pt is Pt*lambda_max(M)
    M = h_u*h_u' - c*(h_f*h_f');  M = (M+M')/2;
    if Pt*max(real(eig(M))) < t
        Rx = []; J = NaN; info.status = 'Infeasible (analytic)'; return
    end

    % Attempt ladder: a 'Failed' status usually means the requested precision
    % was not reached, not that the problem is broken. Retry, but only accept
    % a result whose status is a success AND that passes the residual check below.
    orig_solver = cvx_solver;                           % whatever your install uses
    if strcmpi(orig_solver,'sedumi'), alt = 'sdpt3'; else, alt = 'sedumi'; end
    attempts = { {'high',orig_solver}, {'default',orig_solver}, {'default',alt} };
    bad = {'Failed','Infeasible','Inaccurate/Infeasible','Unbounded','Inaccurate/Unbounded'};
    for a = 1:numel(attempts)
        cvx_solver(attempts{a}{2});
        cvx_precision(attempts{a}{1});
        cvx_begin sdp quiet
            variable Rb(Nt,Nt) hermitian semidefinite
            minimize( trace_inv(Rb) )
            subject to
                real(trace(Rb)) <= 1;
                (real(h_u'*Rb*h_u) - c*real(h_f'*Rb*h_f))*(Pt/S) >= t/S;
        cvx_end
        if ~any(strcmp(cvx_status, bad)), break; end
    end
    cvx_precision default;  cvx_solver(orig_solver);    % restore global settings
    info.attempt = a;
    info.solver  = attempts{a}{2};

    info.status = cvx_status;
    Rx = Pt*Rb;  Rx = (Rx+Rx')/2;
    J  = K0*real(trace(inv(Rx)));

    % Residual of ORIGINAL Eq. (30) with W_u = Rx (identical expression), relative to t
    info.resid  = (real(h_u'*Rx*h_u) - c*real(h_f'*Rx*h_f) - t)/t;
    info.isogap = norm(Rx-(Pt/Nt)*eye(Nt),'fro')/norm((Pt/Nt)*eye(Nt),'fro');
    info.valid  = info.resid > -1e-2 && ...
                  ~any(strcmp(cvx_status, {'Failed','Infeasible','Inaccurate/Infeasible','Unbounded'}));
    if ~info.valid, J = NaN; end
end