%% B-ISAC Stage 2: Tag Estimation (Least Squares - Problem P2.1)
clear; clc;

% 1. System Parameters (From Section IV.B for LS Estimation)
Nt = 16; Nr = 16; 
Pt_dBm = 0; Pt = 10^(Pt_dBm/10); 
sigma_ap2 = 10^(-40/10); sigma_t2  = 10^(-40/10); sigma_u2  = 10^(-40/10);
theta_u = 126;           % UE angle 
theta_max = 45;          % Direction of greatest interference (found in Stage 1)
htu_max = 0.5; alpha_eff = 1.0; 
gamma_uth_dB = 18;       % NOTE: Threshold increased to 18dB for Stage 2
gamma_uth = 10^(gamma_uth_dB/10);

% 2. Define Steering Vectors and Channels 
n_array = (0:(Nt-1)).'; 
a_u = exp(1j * pi * cosd(theta_u) * n_array); 
a_f = exp(1j * pi * cosd(theta_max) * n_array); % Channel for max interference

alpha_u = 0.8;                   
hu = alpha_u * a_u';              
hf = a_f';                        

U = hu' * hu;                    
F = hf' * hf;                    

%% 3. CVX Optimization Block (Solving P2.1)
disp('Starting CVX Optimization for LS Estimation...');

cvx_begin sdp quiet
    % Using Rx as the sample covariance matrix to match your handwritten notes
    variable Rx(Nt, Nt) hermitian semidefinite
    variable Wu(Nt, Nt) hermitian semidefinite
    variable Wt(Nt, Nt) hermitian semidefinite
    
    % Objective: Minimize the Trace of the Inverse of Rx (Minimizes LS Error)
    % We add a tiny noise (1e-8) to the diagonal so the solver doesn't divide by zero
    minimize( trace_inv(Rx + 1e-8 * eye(Nt)) )
    
    subject to
        real(trace(Rx)) <= Pt;
        Rx - Wu - Wt >= 0; 
        
        % UE SINR constraint (Eq 30 flattened)
        term1 = real(trace(U * Wu)); 
        term2 = gamma_uth * real(trace(U * (Rx - Wu)));
        term3 = gamma_uth * alpha_eff * abs(htu_max)^2 * real(trace(F * Rx));
        term4 = gamma_uth * alpha_eff * abs(htu_max)^2 * sigma_t2;
        term5 = gamma_uth * sigma_u2;
        
        term1 - term2 - term3 - term4 - term5 >= 0;
cvx_end

disp('Optimization Complete! Solver Status:');
disp(cvx_status);

%% 4. Extracting Rank-1 Weights (Proposition 1)
Wu_tilde = (Wu * U * Wu') / trace(U * Wu);
Wt_tilde = (Wt * F * Wt') / trace(F * Wt);

wu = Wu_tilde * hu' / sqrt(trace(hu * Wu_tilde * hu'));
wt = Wt_tilde * hf' / sqrt(trace(hf * Wt_tilde * hf'));

rem_power = Rx - Wu_tilde - Wt_tilde;
rem_power = (rem_power + rem_power') / 2; % Ensure perfect symmetry

% --- THE FIX: Eigenvalue Clipping ---
% Break the matrix into Eigenvectors (V) and Eigenvalues (D)
[V, D] = eig(rem_power);

% Force any negative eigenvalues to become a tiny positive number
D = max(real(D), 1e-8); 

% Reconstruct the mathematically perfect, positive-definite matrix
rem_power_fixed = V * D * V';
rem_power_fixed = (rem_power_fixed + rem_power_fixed') / 2; % Enforce symmetry again

% Now Cholesky will work flawlessly every time
Ws = chol(rem_power_fixed, 'lower');

%% 5. Calculate Beampatterns
theta_sweep = 0:1:180;
num_angles = length(theta_sweep);

P_overall = zeros(1, num_angles); P_comm = zeros(1, num_angles);
P_tag = zeros(1, num_angles); P_prob = zeros(1, num_angles);
P_ortho = zeros(1, num_angles); % Baseline Orthogonal Beam

Rx_comm = wu * wu'; Rx_tag = wt * wt'; Rx_prob = Ws * Ws';
Rx_total = Rx_comm + Rx_tag + Rx_prob;
Rx_ortho = (Pt / Nt) * eye(Nt); % Eq 19: Optimal for LS without constraints

for k = 1:num_angles
    a_theta = exp(1j * pi * cosd(theta_sweep(k)) * n_array); 
    
    P_overall(k) = real(a_theta' * Rx_total * a_theta);
    P_comm(k) = real(a_theta' * Rx_comm * a_theta);
    P_tag(k) = real(a_theta' * Rx_tag * a_theta);
    P_prob(k) = real(a_theta' * Rx_prob * a_theta);
    P_ortho(k) = real(a_theta' * Rx_ortho * a_theta);
end

%% 6. Plotting (Reproducing Figure 5)
figure('Name', 'B-ISAC Tag Estimation (LS)', 'Color', 'w');
plot(theta_sweep, 10*log10(P_ortho), 'c-', 'LineWidth', 2); hold on;
plot(theta_sweep, 10*log10(P_overall), 'r-', 'LineWidth', 2); 
plot(theta_sweep, 10*log10(P_comm), 'b:', 'LineWidth', 2);
plot(theta_sweep, 10*log10(P_tag), 'k-.', 'LineWidth', 1.5);
plot(theta_sweep, 10*log10(P_prob), 'g--', 'LineWidth', 1.5);

xline(126, 'k--', 'Comm UE Direction', 'LabelVerticalAlignment', 'top');
xline(45, 'r--', '\theta max', 'LabelVerticalAlignment', 'top');

grid on;
xlabel('\theta (deg)', 'FontWeight', 'bold');
ylabel('Beampattern (dB)', 'FontWeight', 'bold');
legend('Orthogonal Beam (LS Optimal)', 'J.B.LS (Proposed, Overall Signal)', ...
       'J.B.LS (Proposed, Comm Signal)', 'J.B.LS (Proposed, Tag Signal)', ...
       'J.B.LS (Proposed, Dedicated Probing Signal)', 'Location', 'southwest');
axis([0 180 -160 20]);