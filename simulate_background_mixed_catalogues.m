function simulate_background_mixed_catalogues(params)
% Create output folder if it does not exist.
if ~exist(params.save_catalogs_path,'dir')
    mkdir(params.save_catalogs_path);
end

Time_extent = params.Time_extent;
Mmax = params.Mmax;
Mmin = params.Mmin;
beta = params.beta;
K = params.K;
alpha = params.alpha;
p = params.p;
c = params.c;
MaxNumEvents = params.MaxNumEvents;
N_min=params.N_min_check;
N_max=params.N_max_check;
save_catalogs_path = params.save_catalogs_path;
G = params.G;
H = params.H;
sigma_mc =params.sigma_mc;
sigm=params.sig_m;
amu=params.amu;
max_event_to_stop=params.max_event_to_stop;
num_simulations = params.num_simulations;
N_background=params.N_background;

parfor n = 1:num_simulations
    log_message = '';
    valid_catalog = false;
    attempts = 0;
    start_time = tic;
    while ~valid_catalog
        attempts = attempts + 1;
        tic_sim = tic;
        while true
            % Genera catalogo di background
            catalog_background = simulate_gr_catalog_background(N_background, Time_extent, beta, Mmin, Mmax);

            % Se catalogo di background è vuoto → rifai
            if isempty(catalog_background) || height(catalog_background) == 0
                continue;
            end

            % Simula gli aftershock ETAS dal catalogo di background
            [~, ~, catalog_background_aftershocks] = simulate_etas_catalogue_from_background_TG(...
                Time_extent, Mmin, Mmax, beta, K, alpha, p, c, MaxNumEvents, 15, catalog_background);

            % Se catalog_background_aftershocks è vuoto → rifai
            if isempty(catalog_background_aftershocks)
                continue;
            end

            % Se non esiste il campo Magnitude (per sicurezza)
            if ~ismember("Magnitude", catalog_background_aftershocks.Properties.VariableNames)
                continue;
            end

            % CONTROLLO ACCESSORIO: non più di 500000 eventi
            if height(catalog_background_aftershocks) > max_event_to_stop
                continue;  % Troppi eventi, rifai la simulazione
            end

            % Se siamo arrivati qui, tutti i controlli sono passati
            break;
        end

        tic
        Mc_time = estimate_time_dependent_mc_mex(catalog_background_aftershocks, G, H);
        toc
        catalog_thinned = catalog_thinning(catalog_background_aftershocks, sigma_mc, Mc_time, amu, sigm);

        catalog_thinned.Magnitude_binned = round(catalog_thinned.Magnitude,1);
        sim_time = toc(tic_sim);

        n_events = find(catalog_thinned.Time < Time_extent, 1, 'last');


        % Accept catalog if its size is within bounds.
        if n_events >= N_min && n_events <= N_max
            valid_catalog = true;
            total_time = toc(start_time);

            % Costruisci un singolo messaggio di log per questa simulazione
            log_message = sprintf('Catalog %3d/%d: %5d events (attempts: %d, total: %.2fs, last: %.2fs)', ...
                n, num_simulations, n_events, attempts, total_time, sim_time);
        else
            % Messaggio per tentativo fallito
            log_message = sprintf('Catalog %3d: attempt %d failed (size: %d not in [%d, %d], time: %.2fs)', ...
                n, attempts, n_events, N_min, N_max, sim_time);

            % Stampa il messaggio solo se non è valido e continuiamo

            fprintf('%s\n', log_message);

        end
    end
    fprintf('%s\n', log_message);
    % Save catalog to disk.
    saveCatalogData(catalog_thinned, save_catalogs_path, n);
end
fprintf('All %d simulations completed and saved to: %s\n', num_simulations, save_catalogs_path);
end

% Helper function to save catalog as .mat file.
function saveCatalogData(catalog_thinned, base_path, n)
save(fullfile(base_path, sprintf('catalog_thinned_%d.mat', n)), ...
    'catalog_thinned', '-v7.3');
end