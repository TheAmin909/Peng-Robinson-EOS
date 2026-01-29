function Z = solve_cubic_Z(A, B, phase)
% SOLVE_CUBIC_Z Solves the PR cubic equation for compressibility factor Z.
%
%   Z = solve_cubic_Z(A, B, phase)
%
%   Inputs:
%       A     - Dimensionless parameter A
%       B     - Dimensionless parameter B
%       phase - 'L' for liquid, 'V' for vapor
%
%   Outputs:
%       Z     - Compressibility factor (scalar)
%
%   Equation: Z^3 + (B-1)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0

    c2 = B - 1;
    c1 = A - 3*B^2 - 2*B;
    c0 = -(A*B - B^2 - B^3);

    % Find roots of the polynomial [1, c2, c1, c0]
    p = [1, c2, c1, c0];
    r = roots(p);

    % Filter for real roots
    real_roots = r(imag(r) == 0);

    % Filter for physically meaningful roots (Z > B is strictly required for PR, but usually Z > 0)
    % For PR EOS, Z must be > B.
    valid_roots = real_roots(real_roots > B);

    if isempty(valid_roots)
        % Fallback if no roots > B found (should be rare/impossible for valid EOS params)
        % Try just positive roots
        valid_roots = real_roots(real_roots > 0);
        if isempty(valid_roots)
             error('No valid Z roots found.');
        end
    end

    if length(valid_roots) == 1
        Z = valid_roots(1);
    else
        % Multiple roots found
        valid_roots = sort(valid_roots);
        if strcmpi(phase, 'L')
            % Smallest root for liquid
            Z = valid_roots(1);
        elseif strcmpi(phase, 'V')
            % Largest root for vapor
            Z = valid_roots(end);
        else
            error('Invalid phase specified. Use ''L'' or ''V''.');
        end
    end

end
