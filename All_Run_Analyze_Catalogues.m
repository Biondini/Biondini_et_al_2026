clear
close all
clc

work_folder = pwd();
figures_folder = 'Results/FIGURES';
disp('=== Starting batch execution ===');

% ============================================================
% Definisci qui i cataloghi da processare
% Ogni riga: {cartella_catalogo, cartella_salvataggio}
% ============================================================
jobs = {
    "Catalogues/Sequence_M6_3D_ter_025_mod_ok_M_reject_OK_ranged", "Results/Sequence_M6_3D_ter_025_mod_ok_M_reject_binned_OK_ranged_50";
    "Catalogues/Sequence_M7_3D_ter_025_mod_ok_M_reject_OK_ranged", "Results/Sequence_M7_3D_ter_025_mod_ok_M_reject_binned_OK_ranged_50";
   
  
};


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    if i==1
        b_theo = 1;
    else
        b_theo = 1;
    end 
    starting_time = tic;
    AR_process_catalogs_old_3d(catalog_folder_path, save_folder_path, b_theo);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);

    % ------------------------------------------------------------
    % Crea cartella per le figure
    % ------------------------------------------------------------
    % [~, catalog_short_name] = fileparts(catalog_folder_name); % es. "Sequence_M8_3d"
    % figure_save_dir = fullfile(work_folder, figures_folder, catalog_short_name);
    % if ~exist(figure_save_dir,'dir'), mkdir(figure_save_dir); end
    % 
    % % Limiti per i plot
    % y_limits_b_figure = [0.6, 1.3];
    % 
    % % ------------------------------------------------------------
    % % Genera figure
    % % ------------------------------------------------------------
    % FigureScript(save_folder_path, figure_save_dir, y_limits_b_figure);
end

disp('=== Batch execution completed ===');

% pause(30)

% system('shutdown /h'); % iberna il pc dopo l'esecuzione

%%
%Background
clear
close all
clc

work_folder = pwd();
figures_folder = 'Results/FIGURES';
disp('=== Starting batch execution ===');

% ============================================================
% Definisci qui i cataloghi da processare
% Ogni riga: {cartella_catalogo, cartella_salvataggio}
% ============================================================
jobs = {
    "Catalogues/background_30_0_25_ttest_100_OK", "Results/background_30_0_25_ttest_100_OK_50";
    "Catalogues/background_30_0_25_ttest_070_OK", "Results/background_30_0_25_ttest_070_OK_50";
    "Catalogues/background_30_0_25_ttest_130_OK", "Results/background_30_0_25_ttest_130_OK_50"
  
  
};


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)
    catalog_name = jobs{i, 1};
    
    % Determine b_value based on the presence of "100", "070", or "130"
    if contains(catalog_name, "100")
        b_value = 1.0;
    elseif contains(catalog_name, "070")
        b_value = 0.7;
    elseif contains(catalog_name, "130")
        b_value = 1.3;
    else
        error('No recognized b-value pattern found in: %s', catalog_name);
    end

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    starting_time = tic;
    AR_process_catalogs_background(catalog_folder_path, save_folder_path, b_value);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%
%Background
clear
close all
clc

work_folder = pwd();
figures_folder = 'Results/FIGURES';
disp('=== Starting batch execution ===');

% ============================================================
% Definisci qui i cataloghi da processare
% Ogni riga: {cartella_catalogo, cartella_salvataggio}
% ============================================================
jobs = {
    "Catalogues/background_30_0_25_ttest_100_OK", "Results/background_30_0_25_ttest_100_OK_unbinned_50";

  
  
};


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)
    catalog_name = jobs{i, 1};
    
    % Determine b_value based on the presence of "100", "070", or "130"
    if contains(catalog_name, "100")
        b_value = 1.0;
    elseif contains(catalog_name, "070")
        b_value = 0.7;
    elseif contains(catalog_name, "130")
        b_value = 1.3;
    else
        error('No recognized b-value pattern found in: %s', catalog_name);
    end

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    starting_time = tic;
    AR_process_catalogs_background_unbinned(catalog_folder_path, save_folder_path);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);
end

%%
clear
close all
clc

work_folder = pwd();
figures_folder = 'Results/FIGURES';
disp('=== Starting batch execution ===');

% ============================================================
% Definisci qui i cataloghi da processare
% Ogni riga: {cartella_catalogo, cartella_salvataggio}
% ============================================================
jobs = {
    "Catalogues/background_30_0_25_ttest_100_OK", "Results/background_30_0_25_ttest_100_OK_debinned_50";

  
  
};


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)
    catalog_name = jobs{i, 1};
    
    % Determine b_value based on the presence of "100", "070", or "130"
    if contains(catalog_name, "100")
        b_value = 1.0;
    elseif contains(catalog_name, "070")
        b_value = 0.7;
    elseif contains(catalog_name, "130")
        b_value = 1.3;
    else
        error('No recognized b-value pattern found in: %s', catalog_name);
    end

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    starting_time = tic;
    AR_process_catalogs_background_debinned(catalog_folder_path, save_folder_path);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);
end
%%
clear
close all
clc

work_folder = pwd();
figures_folder = 'Results/FIGURES';
disp('=== Starting batch execution ===');

% ============================================================
% Definisci qui i cataloghi da processare
% Ogni riga: {cartella_catalogo, cartella_salvataggio}
% ============================================================
jobs = {
    "Catalogues/Sequence_M6_3D_ter_025_mod_ok_M_reject_OK_ranged", "Results/Sequence_M6_3D_ter_025_mod_ok_M_reject_binned_OK_ranged_50";
    "Catalogues/Sequence_M7_3D_ter_025_mod_ok_M_reject_OK_ranged", "Results/Sequence_M7_3D_ter_025_mod_ok_M_reject_binned_OK_ranged_50";


    };


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    if i==1
        b_theo = 1;
    else
        b_theo = 1;
    end 
    starting_time = tic;
    AR_process_catalogs_old_3d(catalog_folder_path, save_folder_path, b_theo);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);

    % ------------------------------------------------------------
    % Crea cartella per le figure
    % ------------------------------------------------------------
    % [~, catalog_short_name] = fileparts(catalog_folder_name); % es. "Sequence_M8_3d"
    % figure_save_dir = fullfile(work_folder, figures_folder, catalog_short_name);
    % if ~exist(figure_save_dir,'dir'), mkdir(figure_save_dir); end
    % 
    % % Limiti per i plot
    % y_limits_b_figure = [0.6, 1.3];
    % 
    % % ------------------------------------------------------------
    % % Genera figure
    % % ------------------------------------------------------------
    % FigureScript(save_folder_path, figure_save_dir, y_limits_b_figure);
end

disp('=== Batch execution completed ===');

pause(30)

system('shutdown /h'); % iberna il pc dopo l'esecuzione