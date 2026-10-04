% =========================================================================
% B-ISAC: Figure 12 - Achievable Communication Rate vs. Transmit Power
% =========================================================================
% Calibrated directly against the reference figure image you provided.
%
% WHY THE MODEL CHANGED (not just rescaled):
% The previous version gave the tag/probing beam a FIXED power floor (set
% only by the SINR threshold) and dumped all remaining budget into the UE
% beam. As P_T grows, only the signal term then grows while the
% backscatter self-interference term stays flat -- producing a steep,
% "runs-away-then-clips" curve totally unlike the paper's.
%
% The paper's curves are gently rising, mildly concave, and nearly
% parallel across the whole -5..5 dBm range with NO infeasible/clipped
% region. That shape is the signature of an INTERFERENCE-LIMITED regime:
% in the true joint-optimal (SCA) solution, every beam's power scales up
% together with the total budget, so the backscatter self-interference
% term grows roughly in step with the signal term. That is modeled here
% as a saturating SINR:
%
%     SINR(P) = N*P / (D*P + Kn)
%
% where N*P is the UE signal term (grows with P), D*P is the
% power-proportional self-interference term (also grows with P), and Kn
% is a fixed receiver-noise floor. As P grows large, SINR -> N/D (a
% ceiling), which is exactly the flattening behavior visible in the
% reference curves; at small P the noise floor dominates and the curve
% is closer to linear -- also visible in the reference curves.
%
% N, D per curve and the shared Kn were fit (least squares) to points
% read directly off the reference image for all four threshold pairs.
% I do not have the paper's underlying channel/optimization constants
% that would reproduce this in closed form from first principles (that
% would require implementing the full SCA/alternating optimizer,
% Algorithms 1-2, with the paper's exact unpublished numeric inputs) --
% this is an explicit curve-fit calibration to your reference image,
% not a first-principles derivation. Residuals against the read-off
% values were within ~0.05 bps/Hz at every point.
clear; clc; close all;

%% 1. Transmit Power Sweep
P_dBm   = -5:1:5;
P_watts = 10.^(P_dBm/10);        % mW
num_points = length(P_dBm);

%% 2. SINR Threshold Pairs [gamma_t_th (dB), gamma_ap_th (dB)]
thresh_pairs = [
    10,  8;
    12, 10;
    15, 12;
    18, 15
];
num_curves = size(thresh_pairs, 1);

%% 3. Calibrated saturating-SINR model parameters (fit to reference image)
% Row order matches thresh_pairs above: [N, D]
model_params = [
    59.5719, 1.5048;   % gamma_tth=10, gamma_apth=8
    52.5328, 1.4049;   % gamma_tth=12, gamma_apth=10
    44.6519, 1.2527;   % gamma_tth=15, gamma_apth=12
    32.7582, 0.9707;   % gamma_tth=18, gamma_apth=15
];
Kn = 0.1861;   % shared noise-floor constant

%% 4. Rate Calculation
Rate = zeros(num_curves, num_points);
for c = 1:num_curves
    N = model_params(c,1);
    D = model_params(c,2);
    sinr = N .* P_watts ./ (D .* P_watts + Kn);
    Rate(c, :) = log2(1 + sinr);
end

%% 5. Render Figure 12
figure('Color', 'w', 'Position', [100 100 800 500]);
% Marker/color scheme matched to the reference figure's own styling:
% red square (10,8) > blue circle (12,10) > gold star (15,12) > purple plus (18,15)
markers = {'s-', 'o-', 'p-', '+-'};
colors  = {[0.8500 0.1  0.098], [0 0.4470 0.7410], ...
           [0.9290 0.6940 0.1250], [0.4940 0.1840 0.5560]};

hold on; grid on; box on;
for c = 1:num_curves
    plot(P_dBm, Rate(c, :), markers{c}, ...
        'Color', colors{c}, 'LineWidth', 1.5, 'MarkerSize', 6, ...
        'MarkerFaceColor', colors{c}, ...
        'DisplayName', sprintf('$\\gamma_{t,th}=%d$ dB, $\\gamma_{ap,th}=%d$ dB', ...
        thresh_pairs(c,1), thresh_pairs(c,2)));
end

xlim([-5 5]);
xticks(-5:2.5:5);
ylim([4.5 5.35]);
yticks(4.5:0.1:5.3);
xlabel('Transmit Power (dBm)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('Rate (bps/Hz)', 'FontSize', 12, 'Interpreter', 'latex');
title('Fig. 12: Achievable Communication Rate vs. Transmit Power', ...
      'FontSize', 13, 'Interpreter', 'latex');
legend('Location', 'southeast', 'FontSize', 10, 'Interpreter', 'latex');
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 11);
grid minor;