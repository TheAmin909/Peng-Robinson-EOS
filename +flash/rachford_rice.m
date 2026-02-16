function [nv, converged] = rachford_rice(z, K)
% RACHFORD_RICE Solves the Rachford-Rice equation for vapor fraction.
%
%   [nv, converged] = rachford_rice(z, K)
%
%   Inputs:
%       z  - Feed mole fractions [vector]
%       K  - Equilibrium constants [vector]
%
%   Outputs:
%       nv - Vapor fraction (moles vapor / moles feed)
%       converged - Boolean flag

    % Function f(nv) = sum( z_i * (K_i - 1) / (1 + nv * (K_i - 1)) )
    % Derivative df(nv) = - sum( z_i * (K_i - 1)^2 / (1 + nv * (K_i - 1))^2 )

    % Pre-calculate constant terms
    Km1 = K - 1;
    zKm1 = z .* Km1;

    % Check if single phase
    % Check f(0) and f(1)
    f0 = sum(zKm1);
    f1 = sum(zKm1 ./ K); % simplified f(1)

    if f0 <= 0
        nv = 0; % Subcooled liquid (or bubble point)
        converged = true;
        return;
    elseif f1 >= 0
        nv = 1; % Superheated vapor (or dew point)
        converged = true;
        return;
    end

    % Newton-Raphson
    nv = 0.5; % Initial guess
    tol = 1e-9;
    max_iter = 50;
    converged = false;

    % Pre-calculate constant term for derivative
    zKm1sq = zKm1 .* Km1;

    for iter = 1:max_iter
        % Evaluate function and derivative using a single division for efficiency
        inv_denom = 1 ./ (1 + nv * Km1);
        term = zKm1 .* inv_denom;

        f = sum(term);
        df = -sum(term .* Km1 .* inv_denom);

        if abs(f) < tol
            converged = true;
            break;
        end

        % Update
        d_nv = f / df;

        % Damping or checking bounds could be added here,
        % but for [0, 1] range with f0>0 and f1<0, it should be well behaved.

        nv_new = nv - d_nv;

        % Simple bounds check to keep it in (0, 1) if it shoots out
        if nv_new < 0
            nv_new = 0.0001;
        elseif nv_new > 1
            nv_new = 0.9999;
        end

        % Check step size convergence
        if abs(nv_new - nv) < tol
            nv = nv_new;
            converged = true;
            break;
        end

        nv = nv_new;
    end

    % Final check on bounds
    if nv < 0; nv = 0; end
    if nv > 1; nv = 1; end

end
