% benchmark_mixing.m
% Benchmarking script for mixing_rules optimization

clear; clc;

% Load Input Data logic (copied from input_data.m to be standalone)
T = 540;          % Temperature in Rankine
P = 500;          % Pressure in psia
Tc = [343.0, 665.7, 765.3, 845.4, 1111.8];
Pc = [667.8, 616.0, 550.6, 488.6, 305.7];
omega = [0.011, 0.152, 0.199, 0.251, 0.489];
z = [0.50, 0.15, 0.15, 0.10, 0.10];
R = 10.7316;

% Number of iterations for benchmark
N = 10000;

fprintf('Running benchmark with %d iterations...\n', N);

%% Baseline: Standard call
tic;
for i = 1:N
    [Amix, Bmix, bi, aij_sum, ai] = eos.mixing_rules(T, P, Tc, Pc, omega, z);
end
time_baseline = toc;
fprintf('Baseline time: %.6f seconds\n', time_baseline);

%% Optimization: Pre-calculated ai, bi
% Note: This part requires the modified mixing_rules.m to work.
% We calculate ai and bi once.
try
    [~, ~, bi_calc, ~, ai_calc] = eos.mixing_rules(T, P, Tc, Pc, omega, z);

    tic;
    for i = 1:N
        % Call with cached values.
        % This assumes the signature: mixing_rules(T, P, Tc, Pc, omega, z, k_ij, ai, bi)
        % We pass [] for k_ij.
        [Amix, Bmix, bi, aij_sum, ai] = eos.mixing_rules(T, P, Tc, Pc, omega, z, [], ai_calc, bi_calc);
    end
    time_opt = toc;
    fprintf('Optimized time: %.6f seconds\n', time_opt);

    improvement = (time_baseline - time_opt) / time_baseline * 100;
    fprintf('Improvement: %.2f%%\n', improvement);

catch ME
    fprintf('Optimization test failed (likely implementation not ready yet).\n');
    fprintf('Error: %s\n', ME.message);
end
