function [mean_val, std_val, p_val] = compute_p_value_stat(b_values, b_ref)
    % compute_b_stats - Calcola media, deviazione standard e p-value per una serie di b-value
    %
    % INPUT:
    %   b_values - vettore dei b-value (può contenere NaN)
    %   b_ref    - valore di riferimento (es. 1)
    %
    % OUTPUT:
    %   mean_val - media dei b-value validi
    %   std_val  - deviazione standard
    %   p_val    - p-value calcolato con metodo simmetrico

   % Filtra valori invalidi: rimuove, NaN, zero o complessi
    valid_idx = ~isnan(b_values) & (b_values ~= 0) & isreal(b_values);
    b_values = b_values(valid_idx);

    if isempty(b_values)
        mean_val = NaN;
        std_val = NaN;
        p_val = NaN;
        return;
    end

    mean_val = mean(b_values);
    std_val = std(b_values);

    % Calcolo p-value simmetrico come nel tuo codice originale
    num_greater_ref = sum(b_values > b_ref);
    num_greater_mean = sum(b_values > mean_val);
    num_smaller_ref = sum(b_values < b_ref);
    num_smaller_mean = sum(b_values < mean_val);

    if num_greater_mean == 0 || num_smaller_mean == 0
        p_val = NaN;
    else
        p_val = min(num_greater_ref / num_greater_mean, num_smaller_ref / num_smaller_mean);
    end
end
