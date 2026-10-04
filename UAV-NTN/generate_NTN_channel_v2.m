function [h_f, h_b, h_u, h_tu] = generate_NTN_channel_v2(pos_AP, pos_Tag, pos_UE, lambda, d, K_linear, S_W, S_L)
% GENERATE_NTN_CHANNEL_V2  3D UPA Rician channels for UAV/HAPS B-ISAC (corrected).
%
% CHANGES vs generate_NTN_channel (v1), same inputs/outputs so it drops in:
%  1. Steering angle convention. Kanani et al. (Fig. 2, Eqs. 5-6) measure the
%     vertical AoD theta from the z-axis (the normal of the horizontal UPA),
%     so the phase uses sin(theta) = horizontal distance / r.
%     v1 used theta = asin(|dz|/r), i.e. the ELEVATION angle, which points
%     beams in the wrong directions (a user directly below the AP got maximum
%     phase progression instead of broadside). Channel NORMS are unaffected.
%  2. h_b geometry. h_b is the AP's receive channel from the tag, so its
%     steering vector must use the AP-side angles toward the tag. v1 used the
%     tag-side azimuth (phi + pi), which conjugates the steering vector.
%     LoS geometry is now reciprocal with h_f; the NLoS draw is independent.
%  3. h_tu is a SCALAR. Tag and UE are single-antenna (Zhao et al. Sec. II-A),
%     so h_tu is a SISO channel. v1 generated a 16-element vector, which
%     overstated |h_tu|^2 by a factor of S_W*S_L = 16 (12.04 dB).

    h_f  = ap_link(pos_AP, pos_Tag);   % AP -> Tag (forward)
    h_b  = ap_link(pos_AP, pos_Tag);   % Tag -> AP (backward), AP-side geometry
    h_u  = ap_link(pos_AP, pos_UE);    % AP -> UE (communication)
    h_tu = siso_link(pos_Tag, pos_UE); % Tag -> UE (scalar cross-interference)

    function h = ap_link(p_ap, p_gnd)
        v   = p_gnd - p_ap;
        r   = norm(v);
        PL  = (4*pi*r/lambda)^2;                 % free-space path loss (linear)
        sin_th = norm(v(1:2))/r;                 % theta measured from array normal (z-axis)
        phi = atan2(v(2), v(1));                 % azimuth
        idx_W = (0:S_W-1)';  idx_L = (0:S_L-1)';
        aW = exp(-1i*2*pi*d*sin_th*cos(phi)/lambda .* idx_W);
        aL = exp(-1i*2*pi*d*sin_th*sin(phi)/lambda .* idx_L);
        h_LoS  = kron(aW, aL);                   % alpha (x) b, as in Kanani Eq. (4)
        h_NLoS = (randn(S_W*S_L,1) + 1i*randn(S_W*S_L,1))/sqrt(2);
        h = (sqrt(K_linear/(1+K_linear))*h_LoS + sqrt(1/(1+K_linear))*h_NLoS)/sqrt(PL);
    end

    function h = siso_link(p1, p2)
        r  = norm(p1 - p2);
        PL = (4*pi*r/lambda)^2;
        h_NLoS = (randn + 1i*randn)/sqrt(2);
        h = (sqrt(K_linear/(1+K_linear))*exp(-1i*2*pi*r/lambda) + ...
             sqrt(1/(1+K_linear))*h_NLoS)/sqrt(PL);
    end
end