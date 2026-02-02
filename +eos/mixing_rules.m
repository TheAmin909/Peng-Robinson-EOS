function [Amix, Bmix, bi, aij_sum, ai] = mixing_rules(T, P, Tc, Pc, omega, z, k_ij, ai_cached, bi_cached)
% MIXING_RULES Calculates PR-EOS parameters A and B for a mixture.
%
%   [Amix, Bmix, bi, aij_sum, ai] = mixing_rules(T, P, Tc, Pc, omega, z, k_ij, ai_cached, bi_cached)
%
%   Inputs:
%       T     - System Temperature (Rankine)
%       P     - System Pressure (psia)
%       Tc    - Critical Temperatures (Rankine) [vector]
%       Pc    - Critical Pressures (psia) [vector]
%       omega - Acentric Factors [vector]
%       z     - Mole fractions (liquid x or vapor y) [vector]
%       k_ij  - Binary interaction parameters [matrix] (optional, defaults to 0)
%       ai_cached - Cached component attraction parameters (optional)
%       bi_cached - Cached component co-volume parameters (optional)
%
%   Outputs:
%       Amix  - Mixture dimensionless parameter A
%       Bmix  - Mixture dimensionless parameter B
%       bi    - Component co-volume parameters [vector]
%       aij_sum - Sum term used in fugacity calc: sum_j(z_j * sqrt(ai*aj)*(1-kij)) [vector]
%       ai    - Component attraction parameters [vector]

    R = 10.7316; % psia * ft^3 / (lbmol * R)

    n = length(z);

    if nargin < 7 || isempty(k_ij)
        k_ij = zeros(n, n);
    end

    if nargin >= 9 && ~isempty(ai_cached) && ~isempty(bi_cached)
        ai = ai_cached;
        bi = bi_cached;
    else
        % Reduced Temperature
        Tr = T ./ Tc;

        % Kappa (m)
        % Note: Simplified form. For heavy components (w > 0.49), a more complex form exists,
        % but standard PR usually uses this polynomial.
        kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega.^2;
        % Correction for heavier components (optional, typically w > 0.49)
        % if needed: kappa = 0.379642 + 1.48503*omega - 0.164423*omega^2 + 0.016666*omega^3;

        % Alpha function
        alpha = (1 + kappa .* (1 - sqrt(Tr))).^2;

        % Component parameters a_i and b_i
        % a_i = 0.45724 * (R^2 * Tc^2 / Pc) * alpha
        ai = 0.45724 * (R^2 * Tc.^2 ./ Pc) .* alpha;

        % b_i = 0.07780 * (R * Tc / Pc)
        bi = 0.07780 * (R * Tc ./ Pc);
    end

    % Mixture parameters
    % b_mix = sum(z_i * b_i)
    bmix = sum(z .* bi);

    % a_mix = sum(sum(z_i * z_j * a_ij))
    % a_ij = sqrt(a_i * a_j) * (1 - k_ij)

    amix = 0;
    aij_sum = zeros(1, n);

    for i = 1:n
        sum_term = 0;
        for j = 1:n
            aij = sqrt(ai(i) * ai(j)) * (1 - k_ij(i, j));
            sum_term = sum_term + z(j) * aij;
        end
        aij_sum(i) = sum_term;
        amix = amix + z(i) * sum_term;
    end

    % Dimensionless A and B
    % A = a_mix * P / (R^2 * T^2)
    Amix = amix * P / (R^2 * T^2);

    % B = b_mix * P / (R * T)
    Bmix = bmix * P / (R * T);

end
