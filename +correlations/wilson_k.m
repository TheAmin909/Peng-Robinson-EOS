function K = wilson_k(Pc, Tc, omega, P, T)
% WILSON_K Calculates initial equilibrium ratios (K-values) using Wilson's Correlation.
%
%   K = wilson_k(Pc, Tc, omega, P, T)
%
%   Inputs:
%       Pc    - Critical Pressure (psia) [vector]
%       Tc    - Critical Temperature (Rankine) [vector]
%       omega - Acentric Factor [vector]
%       P     - System Pressure (psia) [scalar]
%       T     - System Temperature (Rankine) [scalar]
%
%   Outputs:
%       K     - Initial K-values [vector]

    % Equation: Ki = (Pci / P) * exp(5.37 * (1 + wi) * (1 - Tci / T))

    K = (Pc ./ P) .* exp(5.37 * (1 + omega) .* (1 - Tc ./ T));

end
