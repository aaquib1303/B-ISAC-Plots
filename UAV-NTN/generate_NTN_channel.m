function [h_f, h_b, h_u, h_tu] = generate_NTN_channel(pos_AP, pos_Tag, pos_UE, lambda, d, K_linear, S_W, S_L)
    % GENERATE_NTN_CHANNEL Generates 3D UPA Rician channels for UAV/HAPS-ISAC
    
    % Nested helper function to calculate an individual link
    function h = compute_link(pos_tx, pos_rx)
        % 1. Calculate 3D Distance
        r = norm(pos_tx - pos_rx);
        
        % 2. Calculate Free-Space Path Loss (linear)
        path_loss_linear = (4 * pi * r / lambda)^2;
        
        % 3. Calculate Elevation (theta) and Azimuth (phi)
        dx = pos_rx(1) - pos_tx(1);
        dy = pos_rx(2) - pos_tx(2);
        dz = pos_rx(3) - pos_tx(3);
        
        theta = asin(abs(dz) / r); % Elevation angle [0, pi/2]
        phi = atan2(dy, dx);       % Azimuth angle [-pi, pi]
        
        % 4. Build LoS UPA Steering Vectors
        idx_W = (0:S_W-1)';
        idx_L = (0:S_L-1)';
        
        alpha_vec = exp(-1i * 2 * pi * d * sin(theta) * cos(phi) / lambda .* idx_W);
        b_vec = exp(-1i * 2 * pi * d * sin(theta) * sin(phi) / lambda .* idx_L);
        
        % Kronecker product for the Planar Array
        h_LoS = kron(alpha_vec, b_vec);
        
        % 5. Generate NLoS Rayleigh scattering component
        h_NLoS = (randn(S_W * S_L, 1) + 1i * randn(S_W * S_L, 1)) / sqrt(2);
        
        % 6. Combine using Rician K-factor and Path Loss
        h = (1 / sqrt(path_loss_linear)) * ...
            (sqrt(K_linear / (1 + K_linear)) * h_LoS + sqrt(1 / (1 + K_linear)) * h_NLoS);
    end

    % Compute all four system channels required for B-ISAC
    h_f  = compute_link(pos_AP, pos_Tag);  % AP to Tag (Forward)
    h_b  = compute_link(pos_Tag, pos_AP);  % Tag to AP (Backward)
    h_u  = compute_link(pos_AP, pos_UE);   % AP to UE (Comm)
    h_tu = compute_link(pos_Tag, pos_UE);  % Tag to UE (Cross-interference)
end