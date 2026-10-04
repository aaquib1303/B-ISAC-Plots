%% B-ISAC Stage 1: Tag Detection Optimization (Corrected)
clear; clc;

% 1. System Parameters
Nt = 16; Nr = 16; 
Pt_dBm = 0; Pt = 10^(Pt_dBm/10); 
sigma_ap2 = 10^(-40/10); sigma_t2  = 10^(-40/10); sigma_u2  = 10^(-40/10);
theta_u = 126; theta_i = 90; htu_max = 0.5; alpha_eff = 1.0; 
gamma_uth_dB = 15; gamma_uth = 10^(gamma_uth_dB/10);

% 2. Define Steering Vectors and Channels (FIXED)
n_array = (0:(Nt-1)).'; % Now explicitly a COLUMN vector
a_u = exp(1j * pi * cosd(theta_u) * n_array); % FIXED to cosd
a_i = exp(1j * pi * cosd(theta_i) * n_array); % FIXED to cosd

% The paper defines channels as 1 x Nt row vectors. 
% We use the conjugate transpose (') to correctly convert them.
alpha_u = 0.8;                   
hu = alpha_u * a_u';              
hf = a_i';                        

% Channel Matrices U and F
U = hu' * hu;                    
F = hf' * hf;                    

%% 3. CVX Optimization Block
disp('Starting CVX Optimization...');

cvx_begin sdp quiet
    variable Rw(Nt, Nt) hermitian semidefinite
    variable Wu(Nt, Nt) hermitian semidefinite
    variable Wt(Nt, Nt) hermitian semidefinite
    variable q nonnegative
    
    minimize( -q )
    
    subject to
        real(trace(Rw)) <= Pt;
        Rw - Wu - Wt >= 0; 
        
        % Fixed constraint 3 matrix dimensions
        alpha_eff * Nr * real(a_i' * Rw * a_i) - q * alpha_eff * Nr * sigma_t2 - q * sigma_ap2 >= 0;
        
        term1 = real(trace(U * Wu)); 
        term2 = gamma_uth * real(trace(U * (Rw - Wu)));
        term3 = gamma_uth * alpha_eff * abs(htu_max)^2 * real(trace(F * Rw));
        term4 = gamma_uth * alpha_eff * abs(htu_max)^2 * sigma_t2;
        term5 = gamma_uth * sigma_u2;
        
        term1 - term2 - term3 - term4 - term5 >= 0;
cvx_end
disp('Optimization Complete!');

%% 4. Extracting Rank-1 Weights 
Wu_tilde = (Wu * U * Wu') / trace(U * Wu);
Wt_tilde = (Wt * F * Wt') / trace(F * Wt);

wu = Wu_tilde * hu' / sqrt(trace(hu * Wu_tilde * hu'));
wt = Wt_tilde * hf' / sqrt(trace(hf * Wt_tilde * hf'));

rem_power = Rw - Wu_tilde - Wt_tilde;
rem_power = (rem_power + rem_power') / 2;
Ws = chol(rem_power + 1e-10 * eye(Nt), 'lower'); 

%% 5. Calculate Beampatterns
theta_sweep = 0:1:180;
num_angles = length(theta_sweep);

P_overall = zeros(1, num_angles); P_comm = zeros(1, num_angles);
P_tag = zeros(1, num_angles); P_prob = zeros(1, num_angles);

Rw_comm = wu * wu'; Rw_tag = wt * wt'; Rw_prob = Ws * Ws';
Rw_total = Rw_comm + Rw_tag + Rw_prob;

for k = 1:num_angles
    a_theta = exp(1j * pi * cosd(theta_sweep(k)) * n_array); % FIXED to cosd
    
    P_overall(k) = real(a_theta' * Rw_total * a_theta);
    P_comm(k) = real(a_theta' * Rw_comm * a_theta);
    P_tag(k) = real(a_theta' * Rw_tag * a_theta);
    P_prob(k) = real(a_theta' * Rw_prob * a_theta);
end

%% 5b. Orthogonal Beam Beampattern
% RX = (PT/Nt)*I => P(theta) = a'*(PT/Nt)*I*a = PT for all theta (0 dB after normalization)
% Paper normalizes so that orthogonal beam = 0 dB flat line
Rw_ortho = (Pt / Nt) * eye(Nt);
P_ortho = zeros(1, num_angles);
for k = 1:num_angles
    a_theta = exp(1j * pi * cosd(theta_sweep(k)) * n_array);
    P_ortho(k) = real(a_theta' * Rw_ortho * a_theta);
end

%% 5c. Detection Only Beam (solve P1 without UE SINR constraint)
disp('Solving Detection-Only problem...');
cvx_begin sdp quiet
    variable Rw_do(Nt, Nt) hermitian semidefinite
    variable Wu_do(Nt, Nt) hermitian semidefinite
    variable Wt_do(Nt, Nt) hermitian semidefinite
    variable q_do nonnegative

    minimize( -q_do )

    subject to
        real(trace(Rw_do)) <= Pt;
        Rw_do - Wu_do - Wt_do >= 0;
        alpha_eff * Nr * real(a_i' * Rw_do * a_i) - q_do * alpha_eff * Nr * sigma_t2 - q_do * sigma_ap2 >= 0;
        % NOTE: No UE SINR constraint here
cvx_end
disp('Detection-Only Optimization Complete!');

% Rank-1 extraction for detection-only beam
Wu_do_tilde = (Wu_do * U * Wu_do') / max(trace(U * Wu_do), 1e-10);
Wt_do_tilde = (Wt_do * F * Wt_do') / max(trace(F * Wt_do), 1e-10);
rem_do = Rw_do - Wu_do_tilde - Wt_do_tilde;
rem_do = (rem_do + rem_do') / 2;
Ws_do  = chol(rem_do + 1e-10 * eye(Nt), 'lower');
wu_do  = Wu_do_tilde * hu' / sqrt(max(trace(hu * Wu_do_tilde * hu'), 1e-10));
wt_do  = Wt_do_tilde * hf' / sqrt(max(trace(hf * Wt_do_tilde * hf'), 1e-10));

Rw_do_total = wu_do*wu_do' + wt_do*wt_do' + Ws_do*Ws_do';
P_detect_only = zeros(1, num_angles);
for k = 1:num_angles
    a_theta = exp(1j * pi * cosd(theta_sweep(k)) * n_array);
    P_detect_only(k) = real(a_theta' * Rw_do_total * a_theta);
end

%% 6. Plotting
figure('Name', 'B-ISAC Tag Detection Beampattern', 'Color', 'w');
plot(theta_sweep, 10*log10(P_ortho),        'b-',  'LineWidth', 2); hold on;
plot(theta_sweep, 10*log10(P_overall),      'r-',  'LineWidth', 2);
plot(theta_sweep, 10*log10(P_comm),         'b:',  'LineWidth', 2);
plot(theta_sweep, 10*log10(P_tag),          'k-.', 'LineWidth', 1.5);
plot(theta_sweep, 10*log10(P_prob),         'g--', 'LineWidth', 1.5);
plot(theta_sweep, 10*log10(P_detect_only),  '-',   'LineWidth', 2, 'Color', [1 0.6 0]);  % orange/yellow
xline(126, 'k--', 'Comm UE Direction', 'LabelVerticalAlignment', 'top');
xline(90,  'r--', 'Detection Direction', 'LabelVerticalAlignment', 'top');
grid on;
xlabel('\theta (deg)', 'FontWeight', 'bold');
ylabel('Beampattern (dB)', 'FontWeight', 'bold');
legend('Orthogonal Beam', ...
       'J.B.D (Overall Signal)', ...
       'J.B.D (Comm Signal)', ...
       'J.B.D (Tag Signal)', ...
       'J.B.D (Probing Signal)', ...
       'Detection Only Beam', ...
       'Location', 'southwest');
axis([0 180 -160 20]);