function Mc = estimate_mc_max_curvature(magnitudes, Mc_correction)
%ESTIMATE_MC_MAX_CURVATURE_VECTOR Estimate magnitude of completeness (Mc)
% using the maximum curvature method, directly from a magnitude vector.
%
%   Mc = estimate_mc_max_curvature_vector(magnitudes)
%   Mc = estimate_mc_max_curvature_vector(magnitudes, Mc_correction)
%
% Inputs:
%   magnitudes     - Vector of magnitudes (already binned at 0.1)
%   Mc_correction  - Optional correction (default = 0)
%
% Output:
%   Mc             - Estimated magnitude of completeness

    % Default correction
    if nargin < 2
        Mc_correction = 0;
    end

    % Safety check
    if isempty(magnitudes)
        Mc = NaN;
        return;
    end

    % Define histogram edges (same logic as original)
    edges = min(magnitudes) - 0.05 : 0.1 : max(magnitudes) + 0.05;

    % Histogram
    counts = histcounts(magnitudes, edges);

    % Maximum curvature → bin with highest frequency
    [~, idx] = max(counts);

    % Bin center + correction (same as original version)
    Mc_raw = edges(idx) + 0.05;

    Mc = Mc_raw + Mc_correction;
end
