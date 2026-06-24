function [b_vde, n_diff, b_std_boot, b_std_theo] = compute_bpositive_unbinned( ...
    magnitudes, log10_factor, DelMc, nloop)


b_vde = NaN;
n_diff = NaN;
b_std_boot  = NaN;
b_std_theo = NaN;

if numel(magnitudes) < 2
    return;
end

% differenze
dm  = diff(magnitudes);
pdq = dm(dm >= DelMc - 1e-6);

n_diff = numel(pdq);
if n_diff < 30
    return;
end

% dq
dq = pdq;
mean_dq = mean(dq);

% parametro VdE
arg = 1/(mean_dq-DelMc);
if arg <= 0
    return;
end

b_vde = (1/log10_factor) * arg;
if b_vde <= 0
    b_vde = NaN;
    return;
end

%% -------------------------------------
%   BOOTSTRAP  OTTIMIZZATO
% -------------------------------------
kp = n_diff;

% Generiamo solo gli indici bootstrap necessari
idx = randi(kp, kp * nloop, 1);

% Estrai valori dove serve SENZA creare matrici grandi
sample_dq = dq(idx);

% Calcolo delle medie bootstrap
% reshape in modo efficiente (MATLAB non copia i dati)
sample_dq = reshape(sample_dq, kp, nloop);

mean_dq_bs = mean(sample_dq, 1);

% Applica equazione (15) a ogni campione bootstrap
% Nota: usiamo lo stesso delta_Mth per tutti
b_vals = 1/log10_factor ./ (mean_dq_bs - DelMc);

% Filtra valori non validi (denominatore <= 0)
valid = (mean_dq_bs - DelMc) > 0;
b_vals = b_vals(valid);

% Deviazione standard bootstrap
if ~isempty(b_vals) && numel(b_vals) > 1
    b_std_boot = std(b_vals);
else
    b_std_boot = NaN;
end

%% -------------------------------------
%  std teorico
% -------------------------------------
if n_diff > 0 && b_vde > 0
    % Approssimazione: std ~ b_vde / sqrt(n_diff) (simile a Aki 1965)
    % Questa è un'approssimazione, non la formula esatta del paper
    b_std_theo = b_vde / sqrt(n_diff);
else
    b_std_theo = NaN;
end
end
