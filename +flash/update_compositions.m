function [x, y] = update_compositions(z, K, nv)
% UPDATE_COMPOSITIONS Calculates liquid and vapor compositions.
%
%   [x, y] = update_compositions(z, K, nv)
%
%   Inputs:
%       z  - Feed mole fractions [vector]
%       K  - Equilibrium constants [vector]
%       nv - Vapor fraction
%
%   Outputs:
%       x  - Liquid mole fractions [vector]
%       y  - Vapor mole fractions [vector]

    % x_i = z_i / (1 + nv * (K_i - 1))
    x = z ./ (1 + nv * (K - 1));

    % y_i = K_i * x_i
    y = K .* x;

    % Normalize (just in case)
    x = x / sum(x);
    y = y / sum(y);

end
