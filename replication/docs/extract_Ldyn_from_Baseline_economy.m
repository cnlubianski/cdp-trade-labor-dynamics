% Exact, small replacement for the 693 MB Baseline_economy.mat (which is too large to be transferred into the Claude workspace).
% Run in MATLAB with the current folder = time_varying_fundamentals/Baseline_economy, then copy the result into
% cdp_replication/inputs/ex1_tv/data/ (or set CDP_BASELINE_TV_LDYN in config/paths.env).
% The loop is the one in Example_1_time_varying_fundamentals.m and Employment_effects_Example_3.m, unchanged.
load('Baseline_economy.mat', 'series_mu', 'L0_initial');
L0 = reshape(L0_initial, 23, 50);
Ldyn = zeros(23, 50, 200);
Ldyn(:, :, 1) = L0;
for t = 1:199
    aux0 = reshape(Ldyn(:, :, t), 1150, 1);
    aux1 = repmat(aux0, 1, 1150);
    aux1 = series_mu(:, :, t) .* aux1;
    aux2 = sum(aux1)';
    Ldyn(:, :, t+1) = reshape(aux2, 23, 50);
end
Ldyn(:, :, 200) = 0;
save('Baseline_economy_Ldyn.mat', 'Ldyn', 'L0_initial', '-v7');   % a few hundred kB
