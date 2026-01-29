% input_data.m
% User inputs for VLE Flash Calculation

% System Conditions
T = 540;          % Temperature in Rankine (approx 80 F)
P = 500;          % Pressure in psia

% Component Properties
% Components: [Methane, Propane, n-Butane, n-Pentane, n-Decane]
components = {'C1', 'C3', 'nC4', 'nC5', 'nC10'};

% Critical Temperatures (Rankine)
Tc = [343.0, 665.7, 765.3, 845.4, 1111.8];

% Critical Pressures (psia)
Pc = [667.8, 616.0, 550.6, 488.6, 305.7];

% Acentric Factors
omega = [0.011, 0.152, 0.199, 0.251, 0.489];

% Molecular Weights (lb/lbmol)
MW = [16.04, 44.10, 58.12, 72.15, 142.29];

% Composition (Mole fractions) - ensure sum is 1.0
z = [0.50, 0.15, 0.15, 0.10, 0.10];

% Universal Gas Constant
R = 10.7316; % psia * ft^3 / (lbmol * R)

% Check if composition sums to 1
if abs(sum(z) - 1.0) > 1e-5
    error('Sum of mole fractions must be 1.0');
end

% Display Input Summary
fprintf('--------------------------------------------------\n');
fprintf(' Input Data Summary \n');
fprintf('--------------------------------------------------\n');
fprintf('Temperature: %.2f R\n', T);
fprintf('Pressure:    %.2f psia\n', P);
fprintf('Components:  %d\n', length(components));
fprintf('--------------------------------------------------\n');
