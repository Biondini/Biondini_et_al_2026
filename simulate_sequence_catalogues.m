function simulate_sequence_catalogues(params)
% params.beta = log(10) * 1.0;   % b=1.0
% params.alpha = params.beta*1.23;    % alpha = betaTime_extent
% params.K = 0.001;               % Moderatamente produttivo
% params.c = 0.01;              % 1.44 minuti
% params.p = 1.1;                %>1
% params.Mmax = [];
% params.G = 4.5;
% params.H = 0.95;
% params.amu = 1;
% params.sigma_mc = 0.5;
% params.sig_m = 0.5;
% params.mainshock_mag = 7;
% params.mainshock_time = 0;
% params.Time_extent = 3;
% params.MaxNumEvents = 1000000;
% params.N_aftershock_mainshock = 250000;
% params.save_catalogs_path;
% params.num_simulations;
% params.Check_time = 0.5;
% params.N_min_check = 1000;
% params.N_max_check = 2000;

% Create output folder if it does not exist.
if ~exist(params.save_catalogs_path,'dir')
    mkdir(params.save_catalogs_path);
end



% Settings
% 1. Crea catalogo iniziale con solo il mainshock
input_catalog = table();
input_catalog.t_days = params.mainshock_time;  % Di solito 0
input_catalog.magnitude = params.mainshock_mag;

Time_extent = params.Time_extent;
% Mmin = params.Mmin;
Mmax = params.Mmax;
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
M_mainshock = params.mainshock_mag;


N_aftershock_mainshock=params.N_aftershock_mainshock;
% Integrale legge di Omori
if abs(params.p-1) < 1e-12
    integral = log((3 + params.c) / params.c);
else
    integral = ((3 + params.c)^(1-params.p) - params.c^(1-params.p)) / (1-params.p);
end

Mmin = M_mainshock-log(N_aftershock_mainshock/(integral*params.K))/params.alpha;

%

% SIMULATE_ETAS_FROM_MAINSHOCK
% Simula un catalogo ETAS partendo da un mainshock.
%
% INPUTS:
%   mainshock_mag - Magnitudo del mainshock (es. 6.0)
%   mainshock_time - Tempo del mainshock in giorni (solitamente 0)
%   params - Struttura con parametri ETAS
%   T_days - Durata della simulazione in giorni
%   max_events - Numero massimo di eventi da simulare
%
% OUTPUT:
%   catalog - Tabella con Time (giorni) e Magnitude




% 1. Crea catalogo iniziale con solo il mainshock
input_catalog = table();
input_catalog.Time = params.mainshock_time;  % Di solito 0
input_catalog.magnitude = params.mainshock_mag;
num_simulations = params.num_simulations;

parfor n = 1:num_simulations
    log_message = '';
    valid_catalog = false;
    attempts = 0;
    start_time = tic;

    while ~valid_catalog
        attempts = attempts + 1;
        tic_sim = tic;

        % % 2. Stima preliminare: quanti eventi ci aspettiamo?
        % fprintf('=== SIMULAZIONE ETAS ===\n');
        % fprintf('Mainshock: M=%.1f a t=%.1f giorni\n', mainshock_mag, mainshock_time);
        % fprintf('Parametri: K=%.4f, alpha=%.2f, beta=%.2f, p=%.2f, c=%.4f\n', ...
        %     params.K, params.alpha, params.beta, params.p, params.c);

        % 3. Simula il catalogo ETAS
        while true

            [~, ~, catalog] = simulate_etas_catalogue_from_mainshock_TG(...
                Time_extent, Mmin, Mmax, beta, K, alpha, p, c, ...
                MaxNumEvents, 15, input_catalog);

            % Se catalog è vuoto → simulazione non valida → rifai
            if isempty(catalog)
                continue;
            end

            % Se non esiste il campo Magnitude (per sicurezza)
            if ~ismember("Magnitude", catalog.Properties.VariableNames)
                continue;
            end

            % Controllo sulla magnitudo massima
            if max(catalog.Magnitude) <= M_mainshock
                break;
            end
        end

        % 4. Statistiche finali
        % fprintf('\n=== RISULTATI ===\n');
        % fprintf('Eventi totali generati: %d\n', height(catalog));
        % fprintf('Durata simulazione: %.1f giorni\n', T_days);
        % fprintf('Tasso di eventi: %.2f eventi/giorno\n', height(catalog)/T_days);
        % fprintf('Magnitudo media: %.2f\n', mean(catalog.Magnitude));
        % fprintf('Magnitudo massima: %.2f\n', max(catalog.Magnitude));
        % fprintf('Magnitudo minima: %.2f\n', min(catalog.Magnitude));

        % Time-dependent Mc

        Mc_time = estimate_time_dependent_mc_mex(catalog, G, H);

        % Catalog_thinning.
        catalog_thinned = catalog_thinning(catalog, sigma_mc, Mc_time, amu, sigm);
        catalog_thinned.Magnitude_binned = round(catalog_thinned.Magnitude,1);

        sim_time = toc(tic_sim);
        n_events = find(catalog_thinned.Time < 3, 1, 'last');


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
    % Stampa il messaggio finale di successo per questa simulazione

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