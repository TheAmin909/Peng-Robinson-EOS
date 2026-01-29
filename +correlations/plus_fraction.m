function [Tc, Pc, omega] = plus_fraction(MW, SG)
% PLUS_FRACTION Estimates critical properties for plus fraction components.
%
%   [Tc, Pc, omega] = plus_fraction(MW, SG)
%
%   Inputs:
%       MW    - Molecular Weight (lb/lbmol)
%       SG    - Specific Gravity (water = 1)
%
%   Outputs:
%       Tc    - Critical Temperature (Rankine)
%       Pc    - Critical Pressure (psia)
%       omega - Acentric Factor
%
%   Correlations used:
%       Tc, Pc, Tb: Riazi and Daubert (1987)
%       omega:      Edmister (1958) or Lee-Kesler approximation via Tb/Tc/Pc relation
%                   Here using Edmister approximation with estimated Tb.

    % Riazi-Daubert (1987) constants for Tc (Rankine)
    % Theta = a * MW^b * SG^c
    % Tc
    Tc = 24.2787 * (MW.^0.58848) .* (SG.^0.3596);

    % Pc (psia)
    Pc = 3.12281e9 * (MW.^-2.3125) .* (SG.^2.3201);

    % Boiling Point Tb (Rankine) - Riazi-Daubert
    Tb = 6.77857 * (MW.^0.40167) .* (SG.^0.15829);

    % Edmister correlation for acentric factor
    % w = (3/7) * (log10(Pc/14.7) / (Tc/Tb - 1)) - 1

    omega = (3/7) * (log10(Pc ./ 14.7) ./ (Tc ./ Tb - 1)) - 1;

end
