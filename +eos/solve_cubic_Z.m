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
%   Optimization: Uses analytic solution (Cardano's method) instead of iterative solver.

    c2 = B - 1;
    c1 = A - 3*B^2 - 2*B;
    c0 = -(A*B - B^2 - B^3);

    % Solve x^3 + c2*x^2 + c1*x + c0 = 0
    % Depressed cubic: t^3 + p*t + q = 0, where x = t - c2/3

    Q = (c2^2 - 3*c1) / 9;
    R = (2*c2^3 - 9*c2*c1 + 27*c0) / 54;

    % Discriminant D = Q^3 - R^2
    % If D >= 0, 3 real roots (Trigonometric solution)
    % If D < 0, 1 real root (Cardano solution)

    D = Q^3 - R^2;

    if D >= 0 && Q > 0
        % Three real roots (or repeated real roots where Q > 0)
        % theta = acos(R / sqrt(Q^3))

        ratio = R / sqrt(Q^3);
        % Clamp to [-1, 1] to handle numerical noise
        if ratio > 1
            ratio = 1;
        elseif ratio < -1
            ratio = -1;
        end

        theta = acos(ratio);
        sqrt_Q = sqrt(Q);
        offset = c2 / 3;

        r1 = -2 * sqrt_Q * cos(theta / 3) - offset;
        r2 = -2 * sqrt_Q * cos((theta + 2*pi) / 3) - offset;
        r3 = -2 * sqrt_Q * cos((theta - 2*pi) / 3) - offset;

        real_roots = [r1; r2; r3];

    else
        % One real root (Cardano solution)
        % Also handles the case Q=0 (which implies D <= 0 since R^2 >= 0)

        sqrt_D_neg = sqrt(R^2 - Q^3);
        term1 = -R + sqrt_D_neg;
        term2 = -R - sqrt_D_neg;

        S = nthroot(term1, 3);
        T = nthroot(term2, 3);

        r1 = S + T - c2 / 3;
        real_roots = r1;
    end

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
