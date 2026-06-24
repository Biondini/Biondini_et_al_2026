function [b_more_incomplete, number_of_pairs, b_std_boot, b_std_theo] = compute_b_more_incomplete_binned(binned_magnitudes, event_times_days, magnitude_bin, max_successive_events, phiA_tau_seconds, nloop)
% COMPUTE_B_MORE_INCOMPLETE_BINNED
% Calcolo del b-more-incomplete usando magnitudo già bin-nate
%
% INPUT:
%   binned_magnitudes        - magnitudo già arrotondate al bin desiderato
%   event_times_days         - tempi degli eventi in giorni
%   magnitude_bin            - bin width usato per ΔM (es. 0.1)
%   max_successive_events    - numero massimo di eventi successivi da considerare
%   phiA_tau_seconds         - blinding time per il filtro PhiA (in secondi)
%
% OUTPUT:
%   b_more_incomplete        - valore calcolato (NaN se non calcolabile)
%   number_of_pairs          - numero di coppie usate nel calcolo

% -----------------------------
% Convert PhiA tau da secondi a giorni
% -----------------------------
phiA_tau_days = phiA_tau_seconds / (3600 * 24);

% -----------------------------
% Inizializzazione
% -----------------------------
n_events = numel(binned_magnitudes);
filtered_magnitudes = zeros(1, n_events);
filtered_times      = zeros(1, n_events);

filtered_count = 1;
pair_count     = 0;
sum_dmm        = 0;
one_day_days   = 1;  % limite di 1 giorno

% -----------------------------
% Filtro PhiA sulle magnitudo già bin-nate
% -----------------------------
filtered_magnitudes(filtered_count) = binned_magnitudes(1);
filtered_times(filtered_count)      = event_times_days(1);

for curr_idx = 2:n_events
    add_event = true;

    for prev_idx = curr_idx-1:-1:1
        dt = event_times_days(curr_idx) - event_times_days(prev_idx);
        if dt > phiA_tau_days
            break;
        end
        if binned_magnitudes(curr_idx) < binned_magnitudes(prev_idx)
            add_event = false;
            break;
        end
    end

    if add_event
        filtered_count = filtered_count + 1;
        filtered_magnitudes(filtered_count) = binned_magnitudes(curr_idx);
        filtered_times(filtered_count)      = event_times_days(curr_idx);
    end
end

n_filtered_events = filtered_count;

if n_filtered_events < 2
    b_more_incomplete = NaN;
    number_of_pairs   = NaN;
    b_std_boot = NaN;
    b_std_theo = NaN;
    return;
end

% -----------------------------
% Calcolo b-more-incomplete
% -----------------------------
max_pairs = n_filtered_events - 1;   % massimo numero di coppie possibili
differences = zeros(1, max_pairs);  
dq_count = 0;

for i = 1:(n_filtered_events - max_successive_events)
    for k = 1:max_successive_events
        j = i + k;
        if j > n_filtered_events
            break;
        end

        if (filtered_times(j) - filtered_times(i)) > one_day_days
            break;
        end

        dmm = filtered_magnitudes(j) - filtered_magnitudes(i);
        
        if dmm >= 0
            pair_count = pair_count + 1;
            sum_dmm = sum_dmm + dmm;

            dq_count = dq_count + 1;
            differences(dq_count) = dmm;
            break;
        end
    end
end

if pair_count <30
    b_more_incomplete = NaN;
    number_of_pairs   = NaN;
    b_std_boot = NaN;
    b_std_theo = NaN; 
    return;
end

mean_dmm = sum_dmm / pair_count;
b_more_incomplete = log(1 + magnitude_bin / mean_dmm) / (magnitude_bin * log(10));

% Safety check: se risultato zero, negativo o complesso → NaN
if ~isreal(b_more_incomplete) || b_more_incomplete <= 0
    b_more_incomplete = NaN;
    b_std_boot = NaN;
    b_std_theo = NaN;
    return;
end

number_of_pairs = pair_count;
differences = differences(1:dq_count)';

% ------------------------------------------------
% BOOTSTRAP (solo se il valore iniziale è valido)
% ------------------------------------------------
kp = numel(differences);
if kp < 1
    b_std_boot = NaN;
else
    % draw bootstrap samples: size = kp x nloop
    idx = randi(kp, kp, nloop);
    sample_dq = differences(idx);            % kp x nloop

    % mean per bootstrap sample
    mean_dq_bs = mean(sample_dq, 1);        % 1 x nloop

    % compute b-value per sample
    b_vals = nan(1, nloop);
    valid = mean_dq_bs > 0;
    b_vals(valid) = log(1 + magnitude_bin ./ mean_dq_bs(valid)) / (magnitude_bin * log(10));

    % standard deviation bootstrap
    b_std_boot = std(b_vals, 'omitnan');
end
%% 
% c_parameter = [];
c_parameter = 10^(magnitude_bin*b_more_incomplete);
b1 = (1/(magnitude_bin*log(10)))*log((c_parameter+sqrt(c_parameter/number_of_pairs))/(1+sqrt(c_parameter/number_of_pairs)));
b2 = (1/(magnitude_bin*log(10)))*log((c_parameter-sqrt(c_parameter/number_of_pairs))/(1-sqrt(c_parameter/number_of_pairs)));
b_std_theo = (b2-b1)/2;

end
