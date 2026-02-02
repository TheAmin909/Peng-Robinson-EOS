% main_flash.m
% Main execution script for VLE Flash Calculation

clear; clc;

% Add packages to path (if needed, but usually +packages work if parent is in path)
% Here we assume we run from the root folder.

% 1. Load Input Data
fprintf('Loading input data...\n');
input_data;
% This script should define: T, P, components, Tc, Pc, omega, z, R

% 2. Initialization
fprintf('Initializing K-values using Wilson correlation...\n');
K = correlations.wilson_k(Pc, Tc, omega, P, T);

% Pre-calculate component parameters (ai and bi) as they are constant at fixed T
[~, ~, bi_c, ~, ai_c] = eos.mixing_rules(T, P, Tc, Pc, omega, z);

max_iter = 100;
tol = 1e-14; % Convergence criterion (fugacity equality)

fprintf('Starting Flash Calculation Iterations...\n');
fprintf('%-5s %-12s %-12s\n', 'Iter', 'Error', 'VapFrac');

for iter = 1:max_iter
    % 3. Vapor Fraction (Rachford-Rice)
    [nv, converged_rr] = flash.rachford_rice(z, K);

    if ~converged_rr
        warning('Rachford-Rice did not converge');
    end

    % 4. Phase Compositions
    [x, y] = flash.update_compositions(z, K, nv);

    % 5. EOS Calculations for Liquid Phase
    % Mixing rules
    [Amix_L, Bmix_L, bi_L, aij_sum_L, amix_L] = eos.mixing_rules(T, P, Tc, Pc, omega, x, [], ai_c, bi_c);

    % Solve Cubic for Z Liquid
    Z_L = eos.solve_cubic_Z(Amix_L, Bmix_L, 'L');

    % Fugacity Coefficients Liquid
    phi_L = eos.fugacity_coeff(Z_L, Amix_L, Bmix_L, bi_L, Bmix_L, aij_sum_L, amix_L);

    % 6. EOS Calculations for Vapor Phase
    % Mixing rules
    [Amix_V, Bmix_V, bi_V, aij_sum_V, amix_V] = eos.mixing_rules(T, P, Tc, Pc, omega, y, [], ai_c, bi_c);

    % Solve Cubic for Z Vapor
    Z_V = eos.solve_cubic_Z(Amix_V, Bmix_V, 'V');

    % Fugacity Coefficients Vapor
    phi_V = eos.fugacity_coeff(Z_V, Amix_V, Bmix_V, bi_V, Bmix_V, aij_sum_V, amix_V);

    % 7. Convergence Check
    % Equilibrium condition: f_L = f_V  =>  x * phi_L = y * phi_V
    % Check fugacity ratio: R_i = f_L_i / f_V_i = (x_i * phi_L_i) / (y_i * phi_V_i)

    fugacity_L = x .* phi_L;
    fugacity_V = y .* phi_V;

    % Error: sum of squared log differences of fugacities
    error_val = sum((log(fugacity_L ./ fugacity_V)).^2);

    fprintf('%-5d %-12.2e %-12.5f\n', iter, error_val, nv);

    if error_val < tol
        fprintf('Converged in %d iterations.\n', iter);
        break;
    end

    % 8. Update K-values
    % Successive Substitution: K_new = phi_L / phi_V
    K = phi_L ./ phi_V;

    % Damping could be applied if oscillating, but PR usually converges well.
end

if iter == max_iter
    warning('Flash calculation did not converge within maximum iterations.');
end

% Display Results
fprintf('\n');
fprintf('==========================================================\n');
fprintf('                 VLE FLASH RESULTS                        \n');
fprintf('==========================================================\n');
fprintf('Temperature: %.2f R\n', T);
fprintf('Pressure:    %.2f psia\n', P);
fprintf('Vapor Fraction (Mole %%): %.4f %%\n', nv * 100);
fprintf('----------------------------------------------------------\n');
fprintf('Phase Properties:\n');
fprintf('Liquid Z-Factor: %.6f\n', Z_L);
fprintf('Vapor  Z-Factor: %.6f\n', Z_V);
fprintf('----------------------------------------------------------\n');
fprintf('Component Compositions:\n');
fprintf('%-10s %-12s %-12s %-12s %-12s\n', 'Comp', 'z (Feed)', 'x (Liq)', 'y (Vap)', 'K-value');
for i = 1:length(z)
    fprintf('%-10s %-12.4f %-12.4f %-12.4f %-12.4f\n', ...
        components{i}, z(i), x(i), y(i), K(i));
end
fprintf('==========================================================\n');
