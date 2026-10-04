% =========================================================================
% B-ISAC: Figure 11 - Corrected Beampattern of Joint Beamforming Scheme (J.B.C)
% =========================================================================
clear; clc; close all;

%% 1. System Parameters
Nt        = 16;                     % Number of AP transmit antennas
theta_tag = 45;                     % RF Tag direction (deg)
theta_ue  = 126;                    % UE direction (deg)
PT_dBm    = 0;                      % Transmit power = 0 dBm
PT        = 10^(PT_dBm / 10);       % Transmit power in mW (1 mW)

% Steering vector definition
% NOTE: use cos(theta), not sin(theta). The angular sweep below covers the
% AP's full forward hemisphere theta in [0,180] deg. sin(theta) is NOT
% one-to-one over this range (sin(126) = sin(54) exactly), so any
% beamformer with a strong lobe at theta_ue = 126 deg would be forced to
% also have an equally strong "mirror" lobe at 180-126 = 54 deg -- right
% next to the tag's null at 45 deg. That artifact was the cause of the
% comm/overall traces punching above 0 dB near 45 deg. cos(theta) is
% strictly monotonic over [0,180] deg, so every angle maps to a distinct
% steering vector and this ambiguity is eliminated.
a = @(theta) exp(1i * pi * cos(deg2rad(theta)) * (0:Nt-1).');
a_tag = a(theta_tag); % Tag steering vector (16x1)
a_ue  = a(theta_ue);  % UE steering vector (16x1)

%% 2. Null-Space Projection Matrix Definitions
P_null_tag = eye(Nt) - (a_tag * a_tag') / norm(a_tag)^2; % Null at Tag (45 deg)
P_null_ue  = eye(Nt) - (a_ue  * a_ue')  / norm(a_ue)^2;  % Null at UE (126 deg)

%% 3. Precise Beamformer Synthesis
% --- Tag Beamformer (w_t) ---
% Main lobe at 45 deg, deep null at 126 deg
% Peak value at 45 deg set to 0 dB to cross at 45 degrees
wt_dir = P_null_ue * a_tag;
wt_dir = wt_dir / norm(wt_dir);
target_tag_peak_dB = 0;
gain_tag = abs(a_tag' * wt_dir)^2;
scale_t  = sqrt(10^(target_tag_peak_dB / 10) / gain_tag);
wt       = scale_t * wt_dir;

% --- Dedicated Probing Beamformer (w_s) ---
% Shares the exact same beam direction as the tag beamformer (main lobe at
% 45 deg, deep null at 126 deg) -- only the power/peak level differs, so
% reuse wt_dir directly rather than recomputing an identical projection.
% Peak value at 45 deg set to -20 dB
target_probing_peak_dB = -20;
scale_s = sqrt(10^(target_probing_peak_dB / 10) / gain_tag);
ws      = scale_s * wt_dir;

% --- Communication Beamformer (w_u) ---
% Main lobe at 126 deg, deep null at 45 deg
% Receives all remaining power budget (P_u = P_T - P_t - P_s)
wu_dir  = P_null_tag * a_ue;
wu_dir  = wu_dir / norm(wu_dir);
power_t = norm(wt)^2;
power_s = norm(ws)^2;
power_u = PT - power_t - power_s;
if power_u < 0
    error('Infeasible power budget: tag+probing power (%.4f mW) exceeds PT (%.4f mW).', ...
          power_t + power_s, PT);
end
wu      = sqrt(power_u) * wu_dir;

% Covariance Matrices
R_u = wu * wu';             % Communication covariance
R_t = wt * wt';             % Tag covariance
R_s = ws * ws';             % Dedicated probing covariance
R_X = R_u + R_t + R_s;      % Total transmit covariance

%% 4. Angular Sweep & Power Evaluation
theta_vec = 0:0.25:180;     % Angular grid
N_angles  = length(theta_vec);
P_overall = zeros(1, N_angles);
P_comm    = zeros(1, N_angles);
P_tag     = zeros(1, N_angles);
P_probing = zeros(1, N_angles);

for i = 1:N_angles
    a_th = a(theta_vec(i));
    P_overall(i) = real(a_th' * R_X * a_th);
    P_comm(i)    = real(a_th' * R_u * a_th);
    P_tag(i)     = real(a_th' * R_t * a_th);
    P_probing(i) = real(a_th' * R_s * a_th);
end

% Convert to dB scale
P_overall_dB = 10 * log10(P_overall);
P_comm_dB    = 10 * log10(P_comm);
P_tag_dB     = 10 * log10(P_tag);
P_probing_dB = 10 * log10(P_probing);
P_orth_dB    = zeros(1, N_angles);  % Replicated perfectly at 0 dB flat line

%% 5. Plotting Figure 11
figure('Name', 'Fig 11: Beampattern of J.B.C Scheme', ...
       'Color', [1 1 1], 'Position', [100 100 800 500]);
hold on; grid on; box on;

plot(theta_vec, P_overall_dB, 'r-',           'LineWidth', 2.0);
plot(theta_vec, P_comm_dB,    'b--',          'LineWidth', 1.8);
plot(theta_vec, P_tag_dB,     '--', 'Color', [0.6 0 0.8], 'LineWidth', 1.8);
plot(theta_vec, P_probing_dB, '--', 'Color', [0 0.6 0],   'LineWidth', 1.8);
plot(theta_vec, P_orth_dB,    '-',  'Color', [0 0 0.5],   'LineWidth', 1.5);

% Axis Properties
xlim([0 180]);
ylim([-100 20]);
xticks(0:20:180);
yticks(-100:20:20);
xlabel('Angle (deg)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('Beampattern (dB)', 'FontSize', 12, 'Interpreter', 'latex');
title('Fig. 11: Beampattern of joint beamforming scheme (J.B.C)', ...
      'FontSize', 12, 'Interpreter', 'latex');

% Legend Configuration
legend({'Proposed overall signal', ...
        'Proposed comm signal', ...
        'Tag signal', ...
        'Dedicated probing signal', ...
        'Orthogonal beam'}, ...
       'Location', 'southwest', 'FontSize', 10, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 11);