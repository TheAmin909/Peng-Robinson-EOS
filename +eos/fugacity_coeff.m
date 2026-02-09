function phi = fugacity_coeff(Z, A, B, bi, bmix, aij_sum, amix)
% FUGACITY_COEFF Calculates fugacity coefficients for components.
%
%   phi = fugacity_coeff(Z, A, B, bi, bmix, aij_sum, amix)
%
%   Inputs:
%       Z       - Compressibility factor
%       A       - Mixture dimensionless parameter A
%       B       - Mixture dimensionless parameter B
%       bi      - Component co-volume parameters [vector]
%       bmix    - Mixture co-volume parameter
%       aij_sum - Sum term sum_j(z_j * a_ij) [vector]
%       amix    - Mixture attraction parameter
%
%   Outputs:
%       phi     - Fugacity coefficients [vector]

    sqrt2 = 1.4142135623730951;
    bi_over_bmix = bi ./ bmix;

    % Term 1
    term1 = bi_over_bmix .* (Z - 1);

    % Term 2
    term2 = log(Z - B);

    % Log term for Term 3
    % ln( (Z + (1+sqrt2)B) / (Z + (1-sqrt2)B) )
    log_val = log((Z + (1 + sqrt2) * B) / (Z + (1 - sqrt2) * B));

    % Term 3
    % (A / (2*sqrt2*B)) * (2*aij_sum/amix - bi/bmix) * log_val

    % Avoid division by zero if amix is 0 (unlikely for real fluids)
    if amix == 0
        ratio_a = 0;
    else
        ratio_a = (2 * aij_sum) ./ amix;
    end

    term3 = (A / (2 * sqrt2 * B)) .* (ratio_a - bi_over_bmix) * log_val;

    ln_phi = term1 - term2 - term3;

    phi = exp(ln_phi);

end
