function [all_times, all_mags, catalog] = simulate_etas_catalogue_from_mainshock_TG(...
    T, Mmin, Mmax, beta, K, alpha, p, c, maxEvents, maxGen, input_catalog)

    % Estrai mainshock iniziale
    current_times = input_catalog.Time(:);
    current_mags = input_catalog.magnitude(:);
    M_max = max(current_mags);  % Nota: questo è uno scalare, non un vettore
    
    % Inizializza catalogo
    all_times = current_times;
    all_mags = current_mags;
    
    % Loop sulle generazioni
    for gen = 1:maxGen
        if isempty(current_times)
            break;
        end
        
        % Genera i tempi e le magnitudo degli aftershock
        next_times = [];
        next_mags = [];
        
        for i = 1:length(current_times)
            t0 = current_times(i);
            M_parent = current_mags(i);
            Te = T - t0;
            
            if Te <= 0
                continue;
            end
            
            % =====================================================
            % NUOVO METODO T&G: genera tempi SENZA predeterminare N_i
            % =====================================================
            [time_deltas] = generate_omori_times_TG(M_parent, t0, T, K, alpha, c, p, Mmin);
            % Nota: m0 è la magnitudo minima di completeness (da definire)
            
            if isempty(time_deltas)
                continue;
            end
            
            % =====================================================
            % GENERA MAGNITUDO (il tuo codice, lo lascio identico)
            % =====================================================
            n_off = length(time_deltas);
            mags = sample_GR(n_off, beta, Mmin, M_max);
            
            if any(mags > M_max)
                catalog = [];
                return;
            end
            
            % Aggiungi al catalogo
            next_times = [next_times; t0 + time_deltas];
            next_mags = [next_mags; mags];
        end
        
        % Aggiungi al catalogo totale
        all_times = [all_times; next_times];
        all_mags = [all_mags; next_mags];
        
        % Prepara per la prossima generazione
        current_times = next_times;
        current_mags = next_mags;
        
        % Controlla se abbiamo raggiunto il massimo
        if length(all_times) >= maxEvents
            fprintf('Raggiunto limite di %d eventi\n', maxEvents);
            break;
        end
    end
    
    % Ordina cronologicamente
    [all_times, idx] = sort(all_times);
    all_mags = all_mags(idx);
    
    % Rimuovi eventi fuori dalla finestra temporale
    valid = all_times <= T;
    all_times = all_times(valid);
    all_mags = all_mags(valid);
    
    % Crea tabella finale
    catalog = table(all_times, all_mags, ...
        'VariableNames', {'Time', 'Magnitude'});
    
end
