function AR_process_catalogs_old_3d_unbinned(catalog_folder_path, save_folder_path, b_theo)

%% ==================== PATH ===================
if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

%% ==================== PARAMETRI GENERALI ====================
b = b_theo;


%% ==================== PARAMETRI CALCOLO B ====================
correction_values = -1:0.1:1;
num_corrections = numel(correction_values);

DelMc_values = [0:0.1:0.5, 0.7, 1];

log10_factor = log(10);
aki_factor = 1/log(10);
num_simulations = 10000;
%% Definizione delle finestre temporali
time_windows = {
    [0, 6]/24, [0, 12]/24, [0, 18]/24, [0, 24]/24, [6, 12]/24, [12, 18]/24, [18, 24]/24
    };

num_windows = length(time_windows);

window_names = {
    '0_6_hours',
    '0_12_hours',
    '0_18_hours',
    '0_24_hours',
    '6_12_hours',
    '12_18_hours',
    '18_24_hours'
    };



%% ==================== CARICAMENTO OTTIMIZZATO CATALOGHI ====================
fprintf('Loading and preprocessing catalogs (optimized)...\n');

simulation_data(num_simulations) = struct();

parfor n = 1:num_simulations
   
    % Caricamento catalogo
    data = load(fullfile(catalog_folder_path, sprintf('catalog_thinned_%d.mat', n)));
    cat  = data.catalog_thinned;

    cat.Magnitude_binned = round(cat.Magnitude,1);

    % Vettori dei dati
    mags_binned = cat.Magnitude_binned(:);
    times       = cat.Time(:);

    % Salva solo ciò che serve
    simulation_data(n).Magnitude = cat.Magnitude;
    simulation_data(n).Magnitude_binned = mags_binned;
    simulation_data(n).Time             = times;

    % Mc calcolata direttamente sul vettore
    simulation_data(n).Mc_max_curvature = estimate_mc_max_curvature(mags_binned);

end

fprintf('All catalogs loaded and Mc estimated.\n');


%% ==================== CICLO SU DelMc ====================
for d_idx = 1:numel(DelMc_values)
    DelMc = DelMc_values(d_idx);
    fprintf('Processing DelMc = %.2f\n', DelMc);

    %% ==================== CICLO SULLE FINESTRE TEMPORALI ====================
    for w_idx = 1:num_windows
        current_window = time_windows{w_idx};
        window_name = window_names{w_idx};
        fprintf('  Processing window: %d-%d days\n', current_window(1), current_window(2));
        window_folder = fullfile(save_folder_path, sprintf('DelMc_%.2f', DelMc), window_name);

        if ~exist(window_folder,'dir'), mkdir(window_folder); end

        start_time = current_window(1);
        end_time = current_window(2);

        % Preallocazione matrici globali per tutte le correzioni
        B_matrix_vde_positive = nan(num_simulations, num_corrections);
        B_matrix_vde_negative = nan(num_simulations, num_corrections);
        B_matrix_vde_absolute = nan(num_simulations, num_corrections);
        B_matrix_more_positive = nan(num_simulations, num_corrections);
        B_matrix_more_incomplete = nan(num_simulations, num_corrections);
        B_matrix_aki = nan(num_simulations, num_corrections);
        N_events_matrix = nan(num_simulations, num_corrections);
        N_diff_matrix_vde_positive = nan(num_simulations, num_corrections);
        N_diff_matrix_vde_negative = nan(num_simulations, num_corrections);
        N_diff_matrix_vde_absolute = nan(num_simulations, num_corrections);
        N_diff_matrix_more_positive = nan(num_simulations, num_corrections);
        N_diff_matrix_more_incomplete = nan(num_simulations, num_corrections);

        B_std_boot_matrix_vde_positive = nan(num_simulations, num_corrections);
        B_std_boot_matrix_vde_negative = nan(num_simulations, num_corrections);
        B_std_boot_matrix_vde_absolute = nan(num_simulations, num_corrections);
        B_std_boot_matrix_more_positive = nan(num_simulations, num_corrections);
        B_std_boot_matrix_more_incomplete = nan(num_simulations, num_corrections);
        B_std_boot_matrix_aki = nan(num_simulations, num_corrections);

        B_std_theo_matrix_vde_positive = nan(num_simulations, num_corrections);
        B_std_theo_matrix_vde_negative = nan(num_simulations, num_corrections);
        B_std_theo_matrix_vde_absolute = nan(num_simulations, num_corrections);
        B_std_theo_matrix_more_positive = nan(num_simulations, num_corrections);
        B_std_theo_matrix_more_incomplete = nan(num_simulations, num_corrections);
        B_std_theo_matrix_aki = nan(num_simulations, num_corrections);
        %% ==================== CICLO SULLE CORREZIONI ====================
        for c_idx = 1:num_corrections
            correction = correction_values(c_idx);
            fprintf('  Processing correction = %.2f\n', correction);

            % Parametri di test (usa i tuoi parametri reali)
            params_test = struct();
            params_test.log10_factor = log10_factor;
            params_test.DelMc = DelMc;

            % params_test.dM = dM;
            params_test.aki_factor = aki_factor;
            params_test.lmax = 100;
            params_test.max_successive_events = 100;
            params_test.phiA_tau_seconds = 200;
            params_test.nboot = 100;
            params_test.dtmax=1;

            %% Calcola con la funzione unificata.
            empty_struct = struct('positive', [], 'negative', [], 'absolute', [], ...
                'more_positive', [], 'more_incomplete', [], 'aki', []);
            results = repmat(empty_struct, num_simulations, 1);
            tic
            parfor n = 1:num_simulations
                

                mags_original = simulation_data(n).Magnitude;

                times_original = simulation_data(n).Time;

                % 1. PRIMA applica la maschera temporale
                time_mask_window = (times_original >= start_time) & (times_original <= end_time);

                % 2. Estrai gli eventi nella finestra temporale
                mags_in_window = mags_original(time_mask_window);
                times_in_window = times_original(time_mask_window);

                
                Mc_corr = estimate_mc_max_curvature(round(mags_in_window,1)) + correction;

                mag_mask = mags_in_window >= Mc_corr;
    
                % 3. Eventi finali per l'analisi
                magnitudes = mags_in_window(mag_mask);
                times = times_in_window(mag_mask);
                min_mag=min(magnitudes);

                N_events_matrix(n,c_idx) = numel(magnitudes);
                % params=params_test
                if numel(magnitudes) >= 30
                    % results(n) = compute_all_bvalues(magnitudes, times, params_test);
                    results(n) = compute_all_bvalues_unbinned_mex(magnitudes, times, params_test, min_mag);
                else
                    results(n) = struct('positive', struct('b', nan, 'n_diff', nan, 'std_boot', nan, 'std_theo', nan), ...
                        'negative', struct('b', nan, 'n_diff', nan, 'std_boot', nan, 'std_theo', nan), ...
                        'absolute', struct('b', nan, 'n_diff', nan, 'std_boot', nan, 'std_theo', nan), ...
                        'more_positive', struct('b', nan, 'n_diff', nan, 'std_boot', nan, 'std_theo', nan), ...
                        'more_incomplete', struct('b', nan, 'n_diff', nan, 'std_boot', nan, 'std_theo', nan), ...
                        'aki', struct('b', nan, 'std_boot', nan, 'std_theo', nan));
                end

            end
            toc

            % Extract vector from struct array

            B_matrix_vde_positive(:, c_idx) = arrayfun(@(x) x.positive.b, results)';
            N_diff_matrix_vde_positive(:, c_idx) = arrayfun(@(x) x.positive.n_diff, results)';
            B_std_boot_matrix_vde_positive(:, c_idx) = arrayfun(@(x) x.positive.std_boot, results)';
            B_std_theo_matrix_vde_positive(:, c_idx) = arrayfun(@(x) x.positive.std_theo, results)';

            B_matrix_vde_negative(:, c_idx) = arrayfun(@(x) x.negative.b, results)';
            N_diff_matrix_vde_negative(:, c_idx) = arrayfun(@(x) x.negative.n_diff, results)';
            B_std_boot_matrix_vde_negative(:, c_idx) = arrayfun(@(x) x.negative.std_boot, results)';
            B_std_theo_matrix_vde_negative(:, c_idx) = arrayfun(@(x) x.negative.std_theo, results)';

            B_matrix_vde_absolute(:, c_idx) = arrayfun(@(x) x.absolute.b, results)';
            N_diff_matrix_vde_absolute(:, c_idx) = arrayfun(@(x) x.absolute.n_diff, results)';
            B_std_boot_matrix_vde_absolute(:, c_idx) = arrayfun(@(x) x.absolute.std_boot, results)';
            B_std_theo_matrix_vde_absolute(:, c_idx) = arrayfun(@(x) x.absolute.std_theo, results)';

            B_matrix_more_positive(:, c_idx) = arrayfun(@(x) x.more_positive.b, results)';
            N_diff_matrix_more_positive(:, c_idx) = arrayfun(@(x) x.more_positive.n_diff, results)';
            B_std_boot_matrix_more_positive(:, c_idx) = arrayfun(@(x) x.more_positive.std_boot, results)';
            B_std_theo_matrix_more_positive(:, c_idx) = arrayfun(@(x) x.more_positive.std_theo, results)';

            B_matrix_more_incomplete(:, c_idx) = arrayfun(@(x) x.more_incomplete.b, results)';
            N_diff_matrix_more_incomplete(:, c_idx) = arrayfun(@(x) x.more_incomplete.n_diff, results)';
            B_std_boot_matrix_more_incomplete(:, c_idx) = arrayfun(@(x) x.more_incomplete.std_boot, results)';
            B_std_theo_matrix_more_incomplete(:, c_idx) = arrayfun(@(x) x.more_incomplete.std_theo, results)';

            B_matrix_aki(:, c_idx) = arrayfun(@(x) x.aki.b, results)';
            B_std_boot_matrix_aki(:, c_idx) = arrayfun(@(x) x.aki.std_boot, results)';
            B_std_theo_matrix_aki(:, c_idx) = arrayfun(@(x) x.aki.std_theo, results)';


        end

        %% ==================== CONVERSIONE IN TABELLE ====================
        correction_labels = arrayfun(@(x) sprintf('corr_%.1f', x), correction_values, 'UniformOutput', false);

        B_table_vde_positive  = array2table(B_matrix_vde_positive,  'VariableNames', correction_labels);
        B_table_vde_negative  = array2table(B_matrix_vde_negative,  'VariableNames', correction_labels);
        B_table_vde_absolute  = array2table(B_matrix_vde_absolute,  'VariableNames', correction_labels);
        B_table_more_positive = array2table(B_matrix_more_positive, 'VariableNames', correction_labels);
        B_table_more_incomplete = array2table(B_matrix_more_incomplete, 'VariableNames', correction_labels);
        B_table_aki  = array2table(B_matrix_aki,  'VariableNames', correction_labels);

        [b_vde_positive_mean_vec, b_vde_positive_std_vec, p_value_vde_positive_vec] = compute_b_tables(B_table_vde_positive, b);
        [b_vde_negative_mean_vec, b_vde_negative_std_vec, p_value_vde_negative_vec] = compute_b_tables(B_table_vde_negative, b);
        [b_vde_absolute_mean_vec, b_vde_absolute_std_vec, p_value_vde_absolute_vec] = compute_b_tables(B_table_vde_absolute, b);
        [b_aki_mean_vec, b_aki_std_vec, p_value_aki_vec] = compute_b_tables(B_table_aki, b);
        [b_more_positive_mean_vec, b_more_positive_std_vec, p_value_more_positive_vec] = compute_b_tables(B_table_more_positive, b);
        [b_more_incomplete_mean_vec, b_more_incomplete_std_vec, p_value_more_incomplete_vec] = compute_b_tables(B_table_more_incomplete, b);

        %% ==================== CREAZIONE TABELLE RIASSUNTIVE CON COLONNA CORREZIONE ====================
        Correction = round(correction_values(:), 1);  % colonna dei valori di correzione

        B_mean_table = table(Correction, b_vde_positive_mean_vec',b_vde_negative_mean_vec', b_vde_absolute_mean_vec', b_aki_mean_vec', b_more_positive_mean_vec', b_more_incomplete_mean_vec', ...
            'VariableNames', {'Correction','B_vde_positive_mean','B_vde_negative_mean','B_vde_absolute_mean', 'B_aki_mean', 'B_more_positive_mean', 'B_more_incomplete_mean'});

        std_B_mean_table = table(Correction, b_vde_positive_std_vec',b_vde_negative_std_vec',b_vde_absolute_std_vec', b_aki_std_vec', b_more_positive_std_vec', b_more_incomplete_std_vec', ...
            'VariableNames', {'Correction','B_vde_positive_std','B_vde_negative_std','B_vde_absolute_std', 'B_aki_std', 'B_more_positive_std', 'B_more_incomplete_std'});

        P_value_table = table(Correction, p_value_vde_positive_vec',p_value_vde_negative_vec',p_value_vde_absolute_vec', p_value_aki_vec', p_value_more_positive_vec', p_value_more_incomplete_vec', ...
            'VariableNames', {'Correction','P_vde_positive','P_vde_negative','P_vde_absolute', 'P_aki', 'P_more_positive', 'P_more_incomplete'});

        N_summary_table = table(Correction, ...
            mean(N_events_matrix,1,'omitnan')', std(N_events_matrix,0,1,'omitnan')', ...
            mean(N_diff_matrix_vde_positive,1,'omitnan')', std(N_diff_matrix_vde_positive,0,1,'omitnan')', ...
            mean(N_diff_matrix_vde_negative,1,'omitnan')', std(N_diff_matrix_vde_negative,0,1,'omitnan')', ...
            mean(N_diff_matrix_vde_absolute,1,'omitnan')', std(N_diff_matrix_vde_absolute,0,1,'omitnan')', ...
            mean(N_diff_matrix_more_positive,1,'omitnan')', std(N_diff_matrix_more_positive,0,1,'omitnan')', ...
            mean(N_diff_matrix_more_incomplete,1,'omitnan')', std(N_diff_matrix_more_incomplete,0,1,'omitnan')', ...
            'VariableNames', { ...
            'Correction','N_mean', 'N_std', ...
            'N_diff_vde_positive_mean', 'N_diff_vde_positive_std', ...
            'N_diff_vde_negative_mean', 'N_diff_vde_negative_std', ...
            'N_diff_vde_absolute_mean', 'N_diff_vde_absolute_std', ...
            'N_diff_more_positive_mean', 'N_diff_more_positive_std', ...
            'N_diff_more_incomplete_mean', 'N_diff_more_incomplete_std' ...
            });

        B_std_boot_mean_table = table(Correction, ...
            mean(B_std_boot_matrix_vde_positive,1,'omitnan')', std(B_std_boot_matrix_vde_positive,0,1,'omitnan')', ...
            mean(B_std_boot_matrix_vde_negative,1,'omitnan')', std(B_std_boot_matrix_vde_negative,0,1,'omitnan')', ...
            mean(B_std_boot_matrix_vde_absolute,1,'omitnan')', std(B_std_boot_matrix_vde_absolute,0,1,'omitnan')', ...
            mean(B_std_boot_matrix_more_positive,1,'omitnan')', std(B_std_boot_matrix_more_positive,0,1,'omitnan')', ...
            mean(B_std_boot_matrix_more_incomplete,1,'omitnan')', std(B_std_boot_matrix_more_incomplete,0,1,'omitnan')', ...
            mean(B_std_boot_matrix_aki,1,'omitnan')', std(B_std_boot_matrix_aki,0,1,'omitnan')', ...
            'VariableNames', {'Correction', ...
            'B_std_boot_vde_positive_mean','B_std_boot_vde_positive_std', ...
            'B_std_boot_vde_negative_mean','B_std_boot_vde_negative_std', ...
            'B_std_boot_vde_absolute_mean','B_std_boot_vde_absolute_std', ...
            'B_std_boot_more_positive_mean','B_std_boot_more_positive_std', ...
            'B_std_boot_more_incomplete_mean','B_std_boot_more_incomplete_std', ...
            'B_std_boot_aki_mean','B_std_boot_aki_std'});

        B_std_theo_mean_table = table(Correction, ...
            mean(B_std_theo_matrix_vde_positive,1,'omitnan')', std(B_std_theo_matrix_vde_positive,0,1,'omitnan')', ...
            mean(B_std_theo_matrix_vde_negative,1,'omitnan')', std(B_std_theo_matrix_vde_negative,0,1,'omitnan')', ...
            mean(B_std_theo_matrix_vde_absolute,1,'omitnan')', std(B_std_theo_matrix_vde_absolute,0,1,'omitnan')', ...
            mean(B_std_theo_matrix_more_positive,1,'omitnan')', std(B_std_theo_matrix_more_positive,0,1,'omitnan')', ...
            mean(B_std_theo_matrix_more_incomplete,1,'omitnan')', std(B_std_theo_matrix_more_incomplete,0,1,'omitnan')', ...
            mean(B_std_theo_matrix_aki,1,'omitnan')', std(B_std_theo_matrix_aki,0,1,'omitnan')', ...
            'VariableNames', {'Correction', ...
            'B_std_theo_vde_positive_mean','B_std_theo_vde_positive_std', ...
            'B_std_theo_vde_negative_mean','B_std_theo_vde_negative_std', ...
            'B_std_theo_vde_absolute_mean','B_std_theo_vde_absolute_std', ...
            'B_std_theo_more_positive_mean','B_std_theo_more_positive_std', ...
            'B_std_theo_more_incomplete_mean','B_std_theo_more_incomplete_std', ...
            'B_std_theo_aki_mean','B_std_theo_aki_std'});

        %% ==================== SALVATAGGIO TABELLE ====================
        writetable(B_table_vde_positive, fullfile(window_folder, 'B_table_vde_positive.xlsx'));
        writetable(B_table_vde_negative, fullfile(window_folder, 'B_table_vde_negative.xlsx'));
        writetable(B_table_vde_absolute, fullfile(window_folder, 'B_table_vde_absolute.xlsx'));
        writetable(B_table_more_positive, fullfile(window_folder, 'B_table_more_positive.xlsx'));
        writetable(B_table_more_incomplete, fullfile(window_folder, 'B_table_more_incomplete.xlsx'));
        writetable(B_table_aki, fullfile(window_folder, 'B_table_aki.xlsx'));
        writetable(B_mean_table, fullfile(window_folder, 'B_mean_table.xlsx'));
        writetable(std_B_mean_table, fullfile(window_folder, 'mean_std_B_mean_table.xlsx'));
        writetable(P_value_table, fullfile(window_folder, 'P_value_table.xlsx'));
        writetable(N_summary_table, fullfile(window_folder, 'N_summary_table.xlsx'));
        writetable(B_std_boot_mean_table, fullfile(window_folder, 'B_std_boot_mean_table.xlsx'));
        writetable(B_std_theo_mean_table, fullfile(window_folder, 'B_std_theo_mean_table.xlsx'));
        fprintf('    Tables saved for window %s\n', window_name);
    end
end

fprintf('All tables saved successfully.\n');
end
