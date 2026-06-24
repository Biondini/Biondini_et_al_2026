function [b_aki, b_std_boot, sigma_b_shi] = compute_bvalue_aki(magnitudes, Mc_corr, dM, aki_factor, nloop)
b_aki = NaN;
sigma_b_shi = NaN;
b_std_boot = NaN;

N = numel(magnitudes);
if N < 30
    return;
end

mean_mag = mean(magnitudes);
denom = mean_mag - (Mc_corr - dM/2);

if denom <= 0
    return;
end

% b-value Aki
b_aki = aki_factor / denom;

% errore Shi & Bolt
m_mean = mean(magnitudes);
ss = sum( (magnitudes - m_mean).^2 );
sigma_b_shi = (b_aki^2) * log(10) * sqrt( ss / ( N * (N - 1) ) );

% -------- bootstrap vectorized --------
b_std_boot = NaN;  % default
if N >= 1
    % crea matrici di indici bootstrap: dimensioni = N x nloop
    idx_bs = randi(N, N, nloop);
    sample_mags = magnitudes(idx_bs);  % N x nloop

    % calcola media per ogni colonna (bootstrap)
    mean_bs = mean(sample_mags, 1);    % 1 x nloop

    % calcola b-values bootstrap
    valid = mean_bs > (Mc_corr - dM/2);  % evita denominatore <=0
    b_vals_bs = nan(1, nloop);
    b_vals_bs(valid) = aki_factor ./ (mean_bs(valid) - (Mc_corr - dM/2));

    % deviazione standard bootstrap
    b_std_boot = std(b_vals_bs, 'omitnan');
end

end
