function results = compute_all_bvalues_unbinned_mex(magnitudes, times, params, Mc_corr)
% COMPUTE_ALL_BVALUES_MEX - Wrapper per tutte le funzioni MEX di b-value
%
% INPUT:
%   magnitudes - vettore delle magnitudo
%   times      - vettore dei tempi (per more_incomplete)
%   params     - struttura con parametri:
%       .log10_factor
%       .DelMc
%       .dM
%       .aki_factor
%       .lmax
%       .max_successive_events
%       .phiA_tau_seconds
%       .nboot (default: 100)
%
% OUTPUT:
%   results - struttura con tutti i risultati dei b-values

if nargin < 3
    params = struct();
end
if ~isfield(params, 'nboot'), params.nboot = 100; end
if ~isfield(params, 'Mc_corr'), params.Mc_corr = min(magnitudes); end

fields = {'positive','negative','absolute','more_positive','more_incomplete','aki'};
results = struct();
for f = fields
    results.(f{1}).b = NaN;
    results.(f{1}).n_diff = NaN;
    results.(f{1}).std_boot = NaN;
    results.(f{1}).std_theo = NaN;
end

%% --- POSITIVE ---
[b_pos, n_diff_pos, std_boot_pos, std_theo_pos] = ...
    compute_b_positive_unbinned_mex(magnitudes, params.log10_factor, params.DelMc, params.nboot);

% Pulisci i risultati usando la funzione helper
results.positive = clean_b_result(b_pos, n_diff_pos, std_boot_pos, std_theo_pos, 50);


%% --- NEGATIVE ---
[b_neg, n_diff_neg, std_boot_neg, std_theo_neg] = ...
    compute_b_negative_unbinned_mex(magnitudes, params.log10_factor, params.DelMc, params.nboot);

% Pulisci e salva direttamente in results
results.negative = clean_b_result(b_neg, n_diff_neg, std_boot_neg, std_theo_neg, 50);

%% --- ABSOLUTE ---
[b_abs, n_diff_abs, std_boot_abs, std_theo_abs] = ...
    compute_b_absolute_unbinned_mex(magnitudes, params.log10_factor, params.DelMc, params.nboot);

% Pulisci e salva direttamente in results
results.absolute = clean_b_result(b_abs, n_diff_abs, std_boot_abs, std_theo_abs, 50);



%% --- MORE_POSITIVE ---
[b_more_pos, n_pairs_pos, std_boot_more_pos, std_theo_more_pos] = ...
    compute_b_more_positive_unbinned_mex(magnitudes, times, params.DelMc, ...
                                params.max_successive_events, params.dtmax, params.nboot);

% Pulisci e salva direttamente in results
results.more_positive = clean_b_result(b_more_pos, n_pairs_pos, std_boot_more_pos, std_theo_more_pos, 50);


%% --- MORE_INCOMPLETE ---
[b_more_inc, n_pairs_inc, std_boot_more_inc, std_theo_more_inc] = ...
    compute_b_more_incomplete_unbinned_mex_bmp_DELMC(magnitudes, times, ...
        params.max_successive_events, params.phiA_tau_seconds, params.dtmax, ...
        params.DelMc, params.nboot);  % <-- Aggiunto params.DelMc come 7° parametro
% Pulisci e salva direttamente in results
results.more_incomplete = clean_b_result(b_more_inc, n_pairs_inc, std_boot_more_inc, std_theo_more_inc, 50);

%% --- AKI ---
if length(magnitudes)>=50
[b_aki, std_boot_aki, std_theo_aki] = ...
    compute_b_aki_unbinned_mex(magnitudes, min(magnitudes), params.aki_factor, params.nboot);
results.aki.b = b_aki;
results.aki.std_boot = std_boot_aki;
results.aki.std_theo = std_theo_aki;
else
    results.aki.b = NaN;
results.aki.std_boot = NaN;
results.aki.std_theo = NaN;
end 
end

function out = clean_b_result(b, n_diff, std_boot, std_theo, n_min)
    % Se n_min non viene passato, default = 30
    if nargin < 5
        n_min = 50;
    end

    if n_diff < n_min
        b        = NaN;
        n_diff   = NaN;   % <-- ANCHE QUESTO VIENE AZZERATO
        std_boot = NaN;
        std_theo = NaN;
    end

    out.b        = b;
    out.n_diff   = n_diff;
    out.std_boot = std_boot;
    out.std_theo = std_theo;
end

