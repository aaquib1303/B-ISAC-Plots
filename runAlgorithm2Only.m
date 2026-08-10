function [wu, wt, Ws, rate_history] = runAlgorithm2Only(hu, hf, norm_hb_sq, PT, ...
    gamma_tth, gamma_apth, sigma_t2, sigma_ap2, sigma_u2, alpha_bs, htu, Nt, Imax)
% RUNALGORITHM2ONLY Solves Problem (P4.1.2.1) via Algorithm 2 (SCA).
% Tracks achievable rate from Iteration 0 (initial point) to Iteration Imax.

    c_const   = alpha_bs * norm_hb_sq / gamma_apth;
    rhs_const = alpha_bs * norm_hb_sq * sigma_t2 + sigma_ap2;

    % --- Physical Minimum-Power Initialization ---
    % Compute minimal wt power required to satisfy gamma_tth without starving wu
    gain_ff = norm(hf)^2;
    gain_fu = abs(hf * (hu'/norm(hu)))^2;
    
    Pt_init = (gamma_tth * (gain_fu * PT + sigma_t2)) / (gain_ff + gamma_tth * gain_fu);
    Pt_init = min(0.4 * PT, max(0.05 * PT, Pt_init)); % physical power bounds
    Pu_init = PT - Pt_init;
    
    wu = sqrt(Pu_init) * (hu' / norm(hu));
    wt = sqrt(Pt_init) * (hf' / norm(hf));
    Ws = zeros(Nt, Nt);

    % Allocate rate history array (length Imax + 1 for Iterations 0 to Imax)
    rate_history = zeros(Imax + 1, 1);

    % --- Iteration 0: Initial achievable rate at x = 0 ---
    denom0 = commDenom(hu, hf, wu, wt, Ws, alpha_bs, htu, sigma_t2, sigma_u2);
    gamma_u0 = abs(hu * wu)^2 / denom0;
    rate_history(1) = log2(1 + gamma_u0);

    % --- SCA Iteration Loop (Iterations 1 to Imax) ---
    for inner = 1:Imax
        % 1. Update auxiliary variable y at current beamformers
        denom = commDenom(hu, hf, wu, wt, Ws, alpha_bs, htu, sigma_t2, sigma_u2);
        y = real(hu * wu) / denom;

        % 2. Solve linearized subproblem (P4.1.2.2)
        [wu_next, wt_next, Ws_next, cvx_status] = scaStep(hu, hf, wu, wt, Ws, y, ...
            c_const, rhs_const, gamma_tth, sigma_t2, alpha_bs, htu, sigma_u2, PT, Nt);

        if contains(cvx_status, 'Solved') || contains(cvx_status, 'Inaccurate')
            wu = wu_next;
            wt = wt_next;
            Ws = Ws_next;
        else
            warning('Iteration %d status: %s. Retaining previous state.', inner, cvx_status);
        end

        % 3. Log true achievable rate for iteration 'inner'
        denom_new = commDenom(hu, hf, wu, wt, Ws, alpha_bs, htu, sigma_t2, sigma_u2);
        gamma_u = abs(hu * wu)^2 / denom_new;
        rate_history(inner + 1) = log2(1 + gamma_u);
    end

    % Final Feasibility Diagnostic
    gamma_t_actual = abs(hf*wt)^2 / (abs(hf*wu)^2 + sum(abs(hf*Ws).^2) + sigma_t2);
    Rx_final = wu*wu' + wt*wt' + Ws*Ws';
    gamma_ap_actual = alpha_bs*norm_hb_sq*real(hf*Rx_final*hf') / (alpha_bs*norm_hb_sq*sigma_t2 + sigma_ap2);
    fprintf('    [check] gamma_t = %.2f dB (need >= %.2f dB) | gamma_ap = %.2f dB (need >= %.2f dB)\n', ...
        10*log10(gamma_t_actual), 10*log10(gamma_tth), 10*log10(gamma_ap_actual), 10*log10(gamma_apth));
end

function d = commDenom(hu, hf, wu, wt, Ws, alpha_bs, htu, sigma_t2, sigma_u2)
% Denominator of gamma_u (Eq. 24): interference + noise seen at the UE
    d = abs(hu*wt)^2 + sum(abs(hu*Ws).^2) ...
      + alpha_bs*abs(htu)^2*( abs(hf*wu)^2 + abs(hf*wt)^2 + sum(abs(hf*Ws).^2) + sigma_t2 ) ...
      + sigma_u2;
end

function [wu, wt, Ws, cvx_status] = scaStep(hu, hf, wu_p, wt_p, Ws_p, y, c_const, rhs_const, ...
    gamma_tth, sigma_t2, alpha_bs, htu, sigma_u2, PT, Nt)
% One SCA step: solves Problem (P4.1.2.2) for fixed y
    cvx_begin quiet
        variable wu_v(Nt,1) complex
        variable wt_v(Nt,1) complex
        variable Ws_v(Nt,Nt) complex

        interf = square_abs(hu*wt_v) + sum(square_abs(hu*Ws_v)) ...
               + alpha_bs*abs(htu)^2*( square_abs(hf*wu_v) + square_abs(hf*wt_v) ...
                 + sum(square_abs(hf*Ws_v)) + sigma_t2 ) + sigma_u2;

        obj = 2*y*real(hu*wu_v) - (y^2)*interf;

        lin_lhs = ( 2*real(conj(hf*wu_p)*(hf*wu_v)) - abs(hf*wu_p)^2 ) ...
                + ( 2*real(conj(hf*wt_p)*(hf*wt_v)) - abs(hf*wt_p)^2 ) ...
                + sum( 2*real(conj(hf*Ws_p) .* (hf*Ws_v)) - abs(hf*Ws_p).^2 );

        maximize(obj)
        subject to
            sqrt(1/gamma_tth) * real(hf*wt_v) >= norm([hf*wu_v; (hf*Ws_v).'; sqrt(sigma_t2)]);
            c_const * lin_lhs >= rhs_const;
            square_pos(norm(wu_v)) + square_pos(norm(wt_v)) + square_pos(norm(Ws_v,'fro')) <= PT;
    cvx_end

    if contains(cvx_status,'Solved') || contains(cvx_status,'Inaccurate')
        wu = wu_v; wt = wt_v; Ws = Ws_v;
    else
        wu = wu_p; wt = wt_p; Ws = Ws_p;
    end
end