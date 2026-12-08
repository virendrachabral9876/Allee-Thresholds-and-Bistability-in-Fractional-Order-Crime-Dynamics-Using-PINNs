% ========================================================================
%  NORMALISED SENSITIVITY ANALYSIS OF R_c (OVERLEAF PUBLICATION READY)
% ========================================================================
clear; clc; close all;

%% 1. Base Parameter Values (From Table 3)
P_base.a     = 0.100063;
P_base.r     = 0.10;
P_base.r_A   = 1.199453;
P_base.mu_S  = 0.02;
P_base.mu_C  = 0.02;
P_base.mu_R  = 0.15;
P_base.omega = 0.035;
P_base.delta = 0.1;
P_base.xi    = 0.5;
P_base.L     = 1.0;
P_base.phi   = 0.5;
P_base.p     = 1.0;
P_base.beta  = 0.479279;
P_base.eta   = 0.501103;
P_base.alpha = 0.871214;

% Derived from Table 3: kappa = 0.531666 => q0 = kappa - mu_C = 0.511666
q0_from_table = 0.531666 - P_base.mu_C;
P_base.gamma  = q0_from_table - (P_base.delta * P_base.L) / (1.0 + P_base.xi * P_base.L);

%% 2. Parameters Appearing in R_c
param_names  = {'beta', 'r', 'mu_S', 'phi', 'L', 'r_A', 'gamma', 'delta', 'xi', 'mu_C'};
param_labels = {'\beta', 'r', '\mu_S', '\phi', 'L', 'r_A', '\gamma', '\delta', '\xi', '\mu_C'};

n_params = length(param_names);
sensitivity_indices = zeros(1, n_params);

%% 3. Baseline R_c Calculation
Rc_base = calculate_Rc(P_base);
fprintf('Baseline Reproduction Number (Rc): %.6f\n\n', Rc_base);

if Rc_base <= 0
    error('Baseline Rc must be positive.');
end

%% 4. Central Finite Difference Sensitivity Indices (1% Perturbation)
perturbation = 0.01;

fprintf('========== SENSITIVITY INDICES ==========\n');
for i = 1:n_params
    pname = param_names{i};
    p_val = P_base.(pname);
    
    if p_val <= 0
        error('Parameter %s must be positive.', pname);
    end
    
    P_plus = P_base;
    P_plus.(pname) = p_val * (1.0 + perturbation);
    
    P_minus = P_base;
    P_minus.(pname) = p_val * (1.0 - perturbation);
    
    Rc_plus  = calculate_Rc(P_plus);
    Rc_minus = calculate_Rc(P_minus);
    
    % Normalised sensitivity index: (p / Rc) * (dRc / dp)
    S_idx = (p_val / Rc_base) * (Rc_plus - Rc_minus) / (2.0 * perturbation * p_val);
    sensitivity_indices(i) = S_idx;
    
    fprintf('%-10s : %+0.4f\n', pname, S_idx);
end

%% 5. Parameter Sensitivity Ranking
[~, sort_idx] = sort(abs(sensitivity_indices), 'descend');

fprintf('\n========== SENSITIVITY RANKING ==========\n');
for rank = 1:n_params
    idx = sort_idx(rank);
    val = sensitivity_indices(idx);
    if val > 0
        effect = 'Positive influence';
    elseif val < 0
        effect = 'Negative influence';
    else
        effect = 'No first-order influence';
    end
    fprintf('%2d. %-8s : %+0.4f (%s)\n', rank, param_names{idx}, val, effect);
end

%% 6. Publication-Quality Figure for Overleaf
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1, 1, 8.5, 4.6]);
hold on;

pos_color = [0.22, 0.46, 0.68]; % Clean academic blue
neg_color = [0.80, 0.16, 0.22]; % Clean academic crimson

for i = 1:n_params
    val = sensitivity_indices(i);
    if val >= 0
        bar(i, val, 0.62, 'FaceColor', pos_color, 'EdgeColor', 'k', 'LineWidth', 0.8);
        text(i, val + 0.035, sprintf('%+.2f', val), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'FontName', 'Times New Roman', 'FontSize', 10.5, 'FontWeight', 'bold');
    else
        bar(i, val, 0.62, 'FaceColor', neg_color, 'EdgeColor', 'k', 'LineWidth', 0.8);
        text(i, val - 0.035, sprintf('%+.2f', val), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontName', 'Times New Roman', 'FontSize', 10.5, 'FontWeight', 'bold');
    end
end

yline(0, 'k-', 'LineWidth', 1.0);

% Legend handles
h1 = bar(NaN, NaN, 'FaceColor', pos_color, 'EdgeColor', 'k');
h2 = bar(NaN, NaN, 'FaceColor', neg_color, 'EdgeColor', 'k');
legend([h1, h2], {'Positive: increases R_c', 'Negative: reduces R_c'}, ...
    'Location', 'northeast', 'FontName', 'Times New Roman', 'FontSize', 10.5, 'Box', 'on');

ax = gca;
set(ax, 'XTick', 1:n_params, 'XTickLabel', param_labels, ...
    'FontName', 'Times New Roman', 'FontSize', 11.5, 'LineWidth', 0.9);

xlabel('Model Parameters', 'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Normalised Sensitivity Index (\Upsilon_p^{R_c})', 'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'bold');
title('Normalised Sensitivity Analysis of R_c with Respect to Model Parameters', ...
    'FontName', 'Times New Roman', 'FontSize', 13, 'FontWeight', 'bold');

grid on;
ax.XGrid = 'off';
ax.GridLineStyle = '--';
ax.GridAlpha = 0.25;

ylim([min(sensitivity_indices) - 0.18, max(sensitivity_indices) + 0.18]);
box on;
hold off;

%% 7. Save Files for Overleaf (Vector PDF + 600 DPI PNG)
exportgraphics(fig, 'SCR_Normalised_Sensitivity_Analysis.pdf', 'ContentType', 'vector');
exportgraphics(fig, 'SCR_Normalised_Sensitivity_Analysis.png', 'Resolution', 600);

fprintf('\nSaved successfully for Overleaf:\n');
fprintf('  1. SCR_Normalised_Sensitivity_Analysis.pdf (Vector Graphics)\n');
fprintf('  2. SCR_Normalised_Sensitivity_Analysis.png (600 DPI)\n');

%% ========================================================================
%  LOCAL FUNCTION: REPRODUCTION NUMBER R_c
% ========================================================================
function Rc = calculate_Rc(P)
    % Crime-free equilibrium S0 = 1 - mu_S / r
    S0_eq = 1.0 - (P.mu_S / P.r);
    
    % Effective rehabilitation rate q0
    q0 = P.gamma + (P.delta * P.L) / (1.0 + P.xi * P.L);
    
    % Basic Reproduction Number Rc (for p = 1)
    numerator   = P.beta * S0_eq;
    denominator = (1.0 + P.phi * P.L) * (q0 + P.mu_C + P.r_A);
    
    Rc = numerator / denominator;
end