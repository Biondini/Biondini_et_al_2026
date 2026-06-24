function [b_bmore, count, b_std_boot, b_std_theo, mean_dq] = compute_b_more_positive( ...
    magnitudes, DelMc, lmax, nloop)

magnitude_bin = 0.1;
n = numel(magnitudes);

b_bmore = NaN; count = NaN; b_std_boot = NaN; b_std_theo = NaN; mean_dq = NaN;
if n < 2, return; end

bin = 0.1;

% preallocazione massima
differences = zeros(1,n-1);
dq_count = 0;
sum_dq = 0;
count = 0;

for i = 1:n-lmax
    jmax = min(i+lmax,n);
    diff_vals = magnitudes(i+1:jmax) - magnitudes(i);
    
    idx = find(diff_vals >= 0, 1);
    if ~isempty(idx)
        dmm = diff_vals(idx);
        if dmm >= DelMc - 1e-3
            dq = dmm - DelMc;
            sum_dq = sum_dq + dq;
            count = count + 1;
            dq_count = dq_count + 1;
            differences(dq_count) = dq;
        end
    end
end

if count < 30, return; end

differences = differences(1:dq_count)';
mean_dq = sum_dq / count;

% Eq. 17 di Tinti & Gasperini
b_bmore = log(1 + bin / mean_dq) / (bin * log(10));
if ~isreal(b_bmore) || b_bmore <= 0
    b_bmore = NaN; b_std_boot = NaN; b_std_theo = NaN; return;
end

%% -------------------------
% Bootstrap ottimizzato
%% -------------------------
kp = dq_count;
idx = randi(kp, kp*nloop,1);
sample_dq = reshape(differences(idx), kp, nloop);

mean_dq_bs = mean(sample_dq,1);
b_vals = log(1 + bin ./ mean_dq_bs) / (bin*log(10));

b_std_boot = std(b_vals,'omitnan');

%% -------------------------
% Std teorico
%% -------------------------
c_parameter = 10^(magnitude_bin*b_bmore);
s = sqrt(c_parameter / count);

b1 = log((c_parameter+s)/(1+s)) / (magnitude_bin*log(10));
b2 = log((c_parameter-s)/(1-s)) / (magnitude_bin*log(10));
b_std_theo = (b2-b1)/2;

end
