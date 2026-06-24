% % Folder containing the .mat files
% folder = 'C:\Users\User\Desktop\Codici e Programmi\Matlab\b_analysis_mc\PYTHON\subcatalogs_11';
% 
% for k = 1:10000
%     filename = fullfile(folder, sprintf('catalog_thinned_%d.mat', k));
% 
%     if ~isfile(filename)
%         fprintf("❌ File %d not found.\n", k);
%         continue;
%     end
% 
%     % Load the file
%     data = load(filename);
% 
%     % CASE 1: file contiene già "catalog" → lo rinominiamo
%     if isfield(data, 'catalog')
% 
%         catalog_thinned = data.catalog;   % rinomina
%         save(filename, 'catalog_thinned'); % sovrascrive
% 
%         fprintf("✔ File %d fixed (renamed catalog → catalog_thinned).\n", k);
%         continue;
%     end
% 
%     % CASE 2: contiene già catalog_thinned → non fare nulla
%     if isfield(data, 'catalog_thinned')
% 
%         fprintf("• File %d già corretto.\n", k);
%         continue;
%     end
% 
%     % CASE 3: contiene le variabili originali → creiamo la table
%     if isfield(data, 'Time') && isfield(data, 'Magnitude') && isfield(data, 'Magnitude_binned')
% 
%         catalog_thinned = table(data.Time, data.Magnitude, data.Magnitude_binned, ...
%             'VariableNames', {'Time','Magnitude','Magnitude_binned'});
% 
%         save(filename, 'catalog_thinned');
% 
%         fprintf("✔ File %d rebuilded from raw variables.\n", k);
%         continue;
% 
%     end 
% 
%     fprintf("⚠ File %d has unexpected content.\n", k);
% 
% end
% 
% disp("✔ Tutti i file sono stati corretti.");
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
    "PYTHON\subcatalogs_09", "Results/JAPAN_09_50", 0.9;
    "PYTHON\subcatalogs_10", "Results/JAPAN_10_50", 1.0;
    "PYTHON\subcatalogs_11", "Results/JAPAN_11_50", 1.1;
  
};


% ============================================================
% Loop principale
% ============================================================
for i = 1:size(jobs, 1)

    catalog_folder_name = jobs{i,1};
    save_folder_name    = jobs{i,2};
    b_theo    = jobs{i,3};

    fprintf('\nProcessing: %s → %s\n', catalog_folder_name, save_folder_name);

    catalog_folder_path = fullfile(work_folder, catalog_folder_name);
    save_folder_path    = fullfile(work_folder, save_folder_name);

    % Crea la cartella di salvataggio se non esiste
    if ~exist(save_folder_path,'dir'), mkdir(save_folder_path); end

    % ------------------------------------------------------------
    % Processa il catalogo
    % ------------------------------------------------------------
    starting_time = tic;
    AR_process_catalogs_background(catalog_folder_path, save_folder_path, b_theo);
    elapsed_time = toc(starting_time);
    fprintf('Elapsed time: %.2f minutes\n', elapsed_time/60);
end
