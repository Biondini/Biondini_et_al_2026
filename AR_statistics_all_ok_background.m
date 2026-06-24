%% Parametri generali
clear
close all
warning('off')

clc

delmc_values = {'0.00','0.10','0.20','0.50'};
time_windows = {'0_30 days'};
global b_ref; 
b_ref = 0.7;  % riferimento b-value
base_folder = fullfile(pwd,'Results','background_30_0_25_ttest_130_OK_50');
SOGLIA_DI_PLOT=0.5

%% Loop sulle time window
for tw = 1:1%numel(time_windows)
    time_window = time_windows{tw};
    Statistics = struct();  % reset struct per ogni finestra temporale

    %% Loop su DelMc
    for d = 1:numel(delmc_values)
        delmc_str = delmc_values{d};
        folder_path = fullfile(base_folder, ['DelMc_', delmc_str]);

        % Lista dei file da caricare
        file_list = { ...
            'B_table_vde_positive.xlsx', ...
            'B_table_vde_negative.xlsx', ...
            'B_table_vde_absolute.xlsx', ...
            'B_table_more_positive.xlsx', ...
            'B_table_more_incomplete.xlsx', ...
            'B_table_aki.xlsx', ...
            'B_std_boot_mean_table.xlsx', ...
            'B_mean_table.xlsx'...
            'P_value_table.xlsx'};

        % Tabelle principali che devono avere 10k righe
        main_tables = {'B_table_vde_positive', 'B_table_vde_negative', 'B_table_vde_absolute', ...
            'B_table_more_positive', 'B_table_more_incomplete'};

        BTables = struct();
        for k = 1:numel(file_list)
            file_name = file_list{k};
            file_path = fullfile(folder_path, file_name);

            if exist(file_path,'file')
                T = readtable(file_path);
                [~, name_no_ext, ~] = fileparts(file_name);

                % Se è una tabella principale, aggiungi righe NaN fino a 10k
                if any(strcmp(name_no_ext, main_tables))
                    nRowsDesired = 10000;
                    nRowsCurrent = height(T);
                    if nRowsCurrent < nRowsDesired
                        T_missing = array2table(nan(nRowsDesired - nRowsCurrent, width(T)), ...
                            'VariableNames', T.Properties.VariableNames);
                        T = [T; T_missing];
                    end
                end

                BTables.(name_no_ext) = T;
                fprintf('Loaded table: %s from DelMc_%s, time window %s\n', file_name, delmc_str, time_window);
            else
                warning('File not found: %s', file_path);
            end
        end


        %% Calcolo statistiche
        delmc_field = ['DelMc_', strrep(delmc_str, '.', '_')];
        fields = fieldnames(BTables);
        for k = 1:numel(fields)
            tbl_name = fields{k};
            tbl = BTables.(tbl_name);

            % Se è una tabella speciale, la salvo intera
            if any(strcmp(tbl_name, {'B_std_boot_mean_table', 'B_mean_table', 'P_value_table'}))
                Statistics.(delmc_field).(tbl_name) = tbl;  % tutta la tabella
            else
                % altrimenti calcolo statistiche normalmente
                tbl_mean = mean(tbl, "omitnan");
                ER_perc = Relative_errore_perc(tbl_mean, b_ref);
                SR_perc = success_rate(tbl);
                AbsErr_table = absolute_error(tbl, b_ref);
                Score_tbl = performance_score(tbl, b_ref);

                mask = table2array(SR_perc) < SOGLIA_DI_PLOT;
                
                % Convertiamo tbl_mean in matrice per applicare i NaN (più veloce)
                temp_mean = table2array(tbl_mean);
                temp_mean(mask) = NaN;
                
                % Ricostruiamo la tabella tbl_mean con i valori corretti
                tbl_mean = array2table(temp_mean, 'VariableNames', tbl_mean.Properties.VariableNames);

                Statistics.(delmc_field).(tbl_name).mean = tbl_mean;

                
                %%
                Statistics.(delmc_field).(tbl_name).ER_perc = ER_perc;
                Statistics.(delmc_field).(tbl_name).SR_perc = SR_perc;
                % 1. Identifica le posizioni dove SR_perc è minore di 0.50
                % Accedi ai dati come array usando le parentesi graffe






                Statistics.(delmc_field).(tbl_name).AbsErr = AbsErr_table;
                Statistics.(delmc_field).(tbl_name).PerformanceScore = Score_tbl;
            end
        end

        % --- CREA LA VARIABILE NEL WORKSPACE BASE ---
        assignin('base', delmc_field, Statistics.(delmc_field));

        %%
        % 1. Pulisci il nome della tabella per ottenere il nuovo nome del campo
        % Rimuoviamo la parte 'B_table_' e aggiungiamo '_mean' alla fine
        Statistics.(delmc_field).B_mean_table.B_vde_positive_mean=table2array(Statistics.(delmc_field).B_table_vde_positive.mean)';
        Statistics.(delmc_field).B_mean_table.B_vde_negative_mean=table2array(Statistics.(delmc_field).B_table_vde_negative.mean)';
        Statistics.(delmc_field).B_mean_table.B_vde_absolute_mean=table2array(Statistics.(delmc_field).B_table_vde_absolute.mean)';
        Statistics.(delmc_field).B_mean_table.B_aki_mean=table2array(Statistics.(delmc_field).B_table_aki.mean)';
        Statistics.(delmc_field).B_mean_table.B_more_positive_mean=table2array(Statistics.(delmc_field).B_table_more_positive.mean)';
        Statistics.(delmc_field).B_mean_table.B_more_incomplete_mean=table2array(Statistics.(delmc_field).B_table_more_incomplete.mean)';


         riferimento_nan = table2array(Statistics.(delmc_field).B_table_vde_positive.mean)';
         target = Statistics.(delmc_field).P_value_table.P_vde_positive;
         mask_nan = isnan(riferimento_nan);
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_vde_positive = target;

         riferimento_nan = table2array(Statistics.(delmc_field).B_table_vde_negative.mean)';
         target = Statistics.(delmc_field).P_value_table.P_vde_negative;
         mask_nan = isnan(riferimento_nan);
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_vde_negative = target;

         riferimento_nan = table2array(Statistics.(delmc_field).B_table_vde_absolute.mean)';
         target = Statistics.(delmc_field).P_value_table.P_vde_absolute;
         mask_nan = isnan(riferimento_nan);
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_vde_absolute = target;

         riferimento_nan = table2array(Statistics.(delmc_field).B_table_aki.mean)';
         target = Statistics.(delmc_field).P_value_table.P_aki;
         mask_nan = isnan(riferimento_nan);
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_aki = target;

         riferimento_nan = table2array(Statistics.(delmc_field).B_table_more_positive.mean)';
         target = Statistics.(delmc_field).P_value_table.P_more_positive
         mask_nan = isnan(riferimento_nan)
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_more_positive = target;

         riferimento_nan = table2array(Statistics.(delmc_field).B_table_more_incomplete.mean)';
         target = Statistics.(delmc_field).P_value_table.P_more_incomplete;
         mask_nan = isnan(riferimento_nan);
         target(mask_nan) = NaN;
         Statistics.(delmc_field).P_value_table.P_more_incomplete = target;


        % Esempio test:
        % 'B_table_vde_positive' -> 'B_vde_positive_mean'
        % 'B_table_aki'          -> 'B_aki_mean'
        % 'B_table_more_positive' -> 'B_more_positive_mean'
        
        % 2. Assegna il dato
        
        
    end
    % Crea una versione formattata per il titolo
    formatted_time = strrep(time_window, '_', '-');
    formatted_time = strrep(formatted_time, '-hours', ' hrs')
    plot_b_vertical(Statistics, time_windows{tw}, base_folder, formatted_time, SOGLIA_DI_PLOT);

    plot_success_rate_vertical(Statistics, time_windows{tw}, base_folder, formatted_time, SOGLIA_DI_PLOT)

    allowed_suffix = {'0_00','0_10','0_20','0_50'};

% Poi chiama la funzione passando anche questo parametro
plot_relaive_error_vertical(Statistics, time_windows{tw}, base_folder, formatted_time, allowed_suffix, SOGLIA_DI_PLOT)
    plot_p_vertical(Statistics, time_windows{tw}, base_folder, formatted_time, SOGLIA_DI_PLOT);

end

%%

%% Functions
function table_ER=Relative_errore_perc(table_means, b_ref)
table_ER=((table_means-b_ref)./b_ref).*100;
end

function SR_table =success_rate(tbl)
% Numero di righe per calcolo del success rate colonna per colonna
nRows = height(tbl);

% Calcola il success rate per colonna
SR_perc = sum(~isnan(tbl{:,:}), 1) / nRows;

% Trasformo in tabella e assegno i nomi delle colonne originali
SR_table = array2table(SR_perc, ...
    'VariableNames', tbl.Properties.VariableNames);

end

function AbsErr_table = absolute_error(tbl, b_ref)

% Convertiamo la tabella in un array numerico (tutte colonne)
A = tbl{:,:};

% Calcolo dell'errore assoluto: |b - b_ref|
abs_err = abs(A - b_ref);

% Media per colonna, ignorando i NaN
abs_err_mean = mean(abs_err, "omitnan");

% Costruzione tabella in output
AbsErr_table = array2table(abs_err_mean, ...
    'VariableNames', tbl.Properties.VariableNames);



end

function Perf_table = performance_score(tbl, b_ref)
% PERFORMANCE_SCORE Compute performance score for each column of a table
%
%   Perf_table = performance_score(tbl, b_ref)
%
%   Inputs:
%       tbl   - table with b-values (rows = simulations, columns = corrections)
%       b_ref - reference b-value (scalar)
%
%   Output:
%       Perf_table - table with performance scores for each column

% Numero di righe (simulazioni)
nRows = height(tbl);

% Success rate colonna per colonna
SR = sum(~isnan(tbl{:,:}), 1) / nRows;  % normalizzato tra 0 e 1

% Calcolo media colonna per colonna (valore numerico)
tbl_mean = mean(tbl{:,:}, "omitnan");  % estrai dati numerici con {:,:}

% Errore percentuale assoluto rispetto a b_ref
ER_perc = abs((tbl_mean - b_ref) ./ b_ref);

% Calcolo success rate SR (assumendo SR già calcolato come tabella o vettore)
Perf = SR .* (1 ./ (1 + ER_perc));

% Imposta performance a 0 se media colonna è NaN
Perf(isnan(tbl_mean)) = 0;

% Se vuoi tornare in tabella con i nomi originali
Perf_table = array2table(Perf, 'VariableNames', tbl.Properties.VariableNames);

end

function plot_b_vertical(Statistics, time_window, base_folder, formatted_time, SOGLIA_DI_PLOT, allowed_suffix)

% PLOT_B_VERTICAL - Plotta le curve dei b-value verticali per i blocchi DelMc
%
% Inputs:
%   Statistics    - struct contenente le statistiche dei vari DelMc
%   time_window   - stringa della finestra temporale (es: '0_6_hours')
%   base_folder   - cartella dove salvare la figura
%   allowed_suffix - cell array dei suffissi DelMc da considerare (default: {'0_00','0_10','0_20','0_40','1_00'})

if nargin < 6
    allowed_suffix = {'0_00','0_10','0_20','0_50'};
end

% --- OTTIENI LISTA DEI BLOCCHI DELMC ---
all_names = fieldnames(Statistics);
folder_names = {};
for i = 1:numel(all_names)
    for j = 1:numel(allowed_suffix)
        if endsWith(all_names{i}, allowed_suffix{j})
            folder_names{end+1} = all_names{i};
        end
    end
end

nFigs = length(folder_names);

% --- FIGURA VERTICALE ---
fig = figure('Units','inches','Position',[1 1 5 10]);

t = tiledlayout(nFigs,1);
t.TileSpacing = 'none';
t.Padding = 'none';
sgtitle(sprintf('Average b-values (%s)', formatted_time), 'FontSize', 14, 'FontWeight', 'bold')

for k = 1:nFigs
    folder_field = folder_names{k};
    S = Statistics.(folder_field);

    B_table  = S.B_mean_table;
    B_errors = S.B_std_boot_mean_table;

    ax = nexttile; hold on;

    % --- bande ---
    x_start = -1.05;
    x_end   = 1.05;
    step    = 0.1;
    y_limits = [0.9,1.7];

    colors_patch = [0.9 0.9 0.9; 1 1 1];
    band_idx = 1;
    for x = x_start:step:x_end-step
        patch([x x+step x+step x], ...
            [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
            colors_patch(band_idx,:), ...
            'EdgeColor','none', 'HandleVisibility','off');
        band_idx = 3 - band_idx;
    end

    % --- errorbar curves ---

    % Palette Viridis (ideale per daltonici e stampa in B/N)
    colors_curves = {'#C00000', '#414487', '#006600', '#7030A0', '#FF9900', '#000000'};
    names = {'b^{+}','b^{-}','b^{abs}','b^{++}','b^{inc}','b^{aki}'};
    offsets = [-0.03,-0.02,-0.01,0,0.01,0.02];
    labels_main = {'vde_positive','vde_negative','vde_absolute','more_positive','more_incomplete','aki'};

   % Aggiungi queste liste per differenziare le curve
markers = {'o', 's', 'd', '^', 'v', '+'}; % Cerchio, Quadrato, Rombo, Triangolo, Pentagramma, Esagramma
line_styles = {'-', '-', '-', '-.', '-.', '--'}; % Alterna stili per chiarezza

hold on; % Assicurati che sia attivo per plottare tutto sulla stessa figura

for i = 1:numel(labels_main)
    mfield = ['B_', labels_main{i}, '_mean'];
    efield = ['B_std_boot_', labels_main{i}, '_mean'];
    
    % Combiniamo lo stile della linea e il marcatore
    % Esempio: '--o' (linea tratteggiata con cerchi)
    spec = [line_styles{i}, markers{i}];
    
    errorbar( ...
        B_table.Correction + offsets(i), ...
        B_table.(mfield), ...
        B_errors.(efield), ...
        spec, ... 
        'Color', colors_curves{i}, ...
        'MarkerFaceColor', colors_curves{i}, ...
        'MarkerSize', 4, ...
        'LineWidth', 1, ...
        'DisplayName', names{i});
end
    % --- stile assi ---
    xlim([x_start x_end]);
    ylim(y_limits);
    yline(1.3,':k','LineWidth',2,'HandleVisibility','off');

    xticks(-1:0.2:1);
    yticks(y_limits(1)+0.1:0.1:y_limits(2));
    set(ax,'FontSize',12,'Box','on','Layer','top','LineWidth',2);

    % --- titolo subplot ---
    parts = split(folder_field, '_');
    num1 = parts{end-1};
    num2 = parts{end};
    delta_value = [num1 '.' num2];

    % text(ax, -1.02, y_limits(2)-0.13, ['\DeltaMc = ' delta_value], ...
    %     'FontSize', 12, 'FontWeight', 'bold', ...
    %     'HorizontalAlignment','left', ...
    %     'VerticalAlignment','bottom', ...
    %     'BackgroundColor','white', ...
    %     'EdgeColor','black', ...
    %     'Margin',2);

    % --- rimozione etichette ---
    if k < nFigs
        ax.XTickLabel = [];
    else
        xlabel('\DeltaM_{mcur}');
        lgd = legend('Orientation','horizontal');
        lgd.Location = 'southoutside';
        lgd.NumColumns = 3;
        lgd.FontSize = 11;
        
    end
   
       ylabel(['\DeltaM_{min} = ' delta_value]);
   
end

% --- SALVA FIGURA ---

fig_name = fullfile(base_folder, ['b_vertical_', time_window,'_', num2str(SOGLIA_DI_PLOT * 100), '.tiff']);
print(fig, fig_name, '-dtiff', '-r800');
close(fig);
fprintf('Saved figure: %s\n', fig_name);

end

function plot_p_vertical(Statistics, time_window, base_folder, formatted_time, SOGLIA_DI_PLOT, allowed_suffix)
% PLOT_B_VERTICAL - Plotta le curve dei b-value verticali per i blocchi DelMc
%
% Inputs:
%   Statistics    - struct contenente le statistiche dei vari DelMc
%   time_window   - stringa della finestra temporale (es: '0_6_hours')
%   base_folder   - cartella dove salvare la figura
%   allowed_suffix - cell array dei suffissi DelMc da considerare (default: {'0_00','0_10','0_20','0_40','1_00'})

if nargin < 6
    allowed_suffix = {'0_00','0_10','0_20','0_50'};
end

% --- OTTIENI LISTA DEI BLOCCHI DELMC ---
all_names = fieldnames(Statistics);
folder_names = {};
for i = 1:numel(all_names)
    for j = 1:numel(allowed_suffix)
        if endsWith(all_names{i}, allowed_suffix{j})
            folder_names{end+1} = all_names{i};
        end
    end
end

nFigs = length(folder_names);

% --- FIGURA VERTICALE ---
fig = figure('Units','inches','Position',[1 1 5 10]);
t = tiledlayout(nFigs,1);
t.TileSpacing = 'none';
t.Padding = 'none';
sgtitle(sprintf('p-values (%s)', formatted_time), 'FontSize', 14, 'FontWeight', 'bold')

for k = 1:nFigs
    folder_field = folder_names{k};
    S = Statistics.(folder_field);

    P_table  = S.P_value_table;
    
    ax = nexttile; hold on;

    % --- bande ---
    x_start = -1.05;
    x_end   = 1.05;
    step    = 0.1;
    y_limits = [0,1];

    colors_patch = [0.9 0.9 0.9; 1 1 1];
    band_idx = 1;
    for x = x_start:step:x_end-step
        patch([x x+step x+step x], ...
            [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
            colors_patch(band_idx,:), ...
            'EdgeColor','none', 'HandleVisibility','off');
        band_idx = 3 - band_idx;
    end

    % --- errorbar curves ---
   % --- Setup per accessibilità ---
 colors_curves = {'#C00000', '#414487', '#006600', '#7030A0', '#FF9900', '#000000'};
names = {'b^{+}','b^{-}','b^{abs}','b^{++}','b^{inc}','b^{aki}'};
offsets = [-0.03,-0.02,-0.01,0,0.01,0.02];
labels_main = {'vde_positive','vde_negative','vde_absolute','more_positive','more_incomplete','aki'};
markers = {'o', 's', 'd', '^', 'v', '+'}; 
line_styles = {'-', '-', '-', '-.', '-.', '--'}; 

hold on;

for i = 1:numel(labels_main)
    mfield = ['P_', labels_main{i}];
    x = P_table.Correction + offsets(i);
    y = P_table.(mfield);
    
    % 1. Linea: usa lo stile definito in line_styles
    plot(x, y, line_styles{i}, 'Color', colors_curves{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    
    % 2. Marcatori: usa il marker definito in markers
    scatter(x, y, 40, ...
        'Marker', markers{i}, ...
        'MarkerEdgeColor', colors_curves{i}, ...
        'MarkerFaceColor', colors_curves{i}, ...
        'DisplayName', names{i});
end

    % --- stile assi ---
%     xlim([x_start x_end]);
%     ylim(y_limits);
%     yline(1,':k','LineWidth',1.5,'HandleVisibility','off');
% 
%     xticks(-1:0.2:1);
%     % yticks(y_limits(1)+0.1:0.1:y_limits(2));
%     set(ax,'FontSize',12,'Box','on','Layer','top','LineWidth',2);
%     % --- stile assi ---
% xlim([x_start x_end]);
% ylim([0 1]);                 % <-- nuovo limite y
% % set(ax, 'YScale', 'log');        % <-- asse y logaritmico
% yline(1, ':k', 'LineWidth', 1.5, 'HandleVisibility','off');
% % yticks([0.001 0.01 0.1 1]);      % posizione dei tick
% % yticklabels({'','0.01','0.1','1'});  % numeri “normali”
xlim([x_start x_end]);
    ylim(y_limits);
    yline(1,':k','LineWidth',1.5,'HandleVisibility','off');

    xticks(-1:0.2:1);
    yticks(y_limits(1)+0.1:0.1:y_limits(2));
    set(ax,'FontSize',12,'Box','on','Layer','top','LineWidth',2);



    % --- titolo subplot ---
    parts = split(folder_field, '_');
    num1 = parts{end-1};
    num2 = parts{end};
    delta_value = [num1 '.' num2];

    % text(ax, -1.02, y_limits(2)-0.13, ['\DeltaMc = ' delta_value], ...
    %     'FontSize', 12, 'FontWeight', 'bold', ...
    %     'HorizontalAlignment','left', ...
    %     'VerticalAlignment','bottom', ...
    %     'BackgroundColor','white', ...
    %     'EdgeColor','black', ...
    %     'Margin',2);

    % --- rimozione etichette ---
    if k < nFigs
        ax.XTickLabel = [];
    else
        xlabel('\DeltaM_{mcur}');
        lgd = legend('Orientation','horizontal');
        lgd.Location = 'southoutside';
        lgd.NumColumns = 3;
        lgd.FontSize = 11;
    end
   
        ylabel(['\DeltaM_{min} = ' delta_value]);
   
end

% --- SALVA FIGURA ---
fig_name = fullfile(base_folder, ['P_vertical_', time_window,'_', num2str(SOGLIA_DI_PLOT * 100), '.tiff']);
print(fig, fig_name, '-dtiff', '-r800');
close(fig);
fprintf('Saved figure: %s\n', fig_name);

end


function plot_success_rate_vertical(Statistics, time_window, base_folder, formatted_time, allowed_suffix)
% PLOT_B_VERTICAL - Plotta le curve dei b-value verticali per i blocchi DelMc
%
% Inputs:
%   Statistics    - struct contenente le statistiche dei vari DelMc
%   time_window   - stringa della finestra temporale (es: '0_6_hours')
%   base_folder   - cartella dove salvare la figura
%   allowed_suffix - cell array dei suffissi DelMc da considerare (default: {'0_00','0_10','0_20','0_40','1_00'})

if nargin < 6
    allowed_suffix = {'0_00','0_10','0_20','0_50'};
end

% --- OTTIENI LISTA DEI BLOCCHI DELMC ---
all_names = fieldnames(Statistics);
folder_names = {};
for i = 1:numel(all_names)
    for j = 1:numel(allowed_suffix)
        if endsWith(all_names{i}, allowed_suffix{j})
            folder_names{end+1} = all_names{i};
        end
    end
end

nFigs = length(folder_names);

% --- FIGURA VERTICALE ---
fig = figure('Units','inches','Position',[1 1 5 10]);
t = tiledlayout(nFigs,1);
t.TileSpacing = 'none';
t.Padding = 'none';
sgtitle(sprintf('Success rate (%s)', formatted_time), 'FontSize', 14, 'FontWeight', 'bold');  % <-- titolo generale

for k = 1:nFigs
    folder_field = folder_names{k};
    S = Statistics.(folder_field);
   % Prendi solo i campi che hanno SR_perc
   % Crea la tabella con la colonna di correction
SR_table_ = table();

% Aggiungi le colonne SR_perc direttamente
fields = fieldnames(S);
for jj = 1:numel(fields)
    tbl = S.(fields{jj});
    if isfield(tbl, 'SR_perc')
         SR_array = tbl.SR_perc{:,:};   % {:,:} converte la tabella in array
        SR_table_.(fields{jj}) = SR_array'*100;
    end
end
    SR_table_.correction  = (-1:0.1:1)'
   
   

    ax = nexttile; hold on;

    % --- bande ---
    x_start = -1.05;
    x_end   = 1.05;
    step    = 0.1;
    y_limits = [-3,103];

    colors_patch = [0.9 0.9 0.9; 1 1 1];
    band_idx = 1;
    for x = x_start:step:x_end-step
        patch([x x+step x+step x], ...
            [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
            colors_patch(band_idx,:), ...
            'EdgeColor','none', 'HandleVisibility','off');
        band_idx = 3 - band_idx;
    end

    % --- errorbar curves ---
    colors_curves = {[1, 0, 0.2], [0, 0.2, 1], [0.2, 0.8, 0.4], ...
        [0.6, 0.2, 0], [0.8, 0, 1], [0, 0, 0]};
    names = {'b^{+}','b^{-}','b^{abs}','b^{++}','b^{inc}','b^{aki}'};
    offsets = [-0.03,-0.02,-0.01,0,0.01,0.02];
    labels_main = {'vde_positive','vde_negative','vde_absolute','more_positive','more_incomplete','aki'};

    for i = 1:numel(labels_main)
        mfield = ['B_table_', labels_main{i}];
       
         x = SR_table_.correction + offsets(i);
    y = SR_table_.(mfield);

    % --- line connecting the points (dashed) ---
    plot(x, y, ':', 'Color', colors_curves{i}, 'LineWidth', 1, 'HandleVisibility','off');

    % --- scatter markers on top ---
    scatter(x, y, 30, ...
        'MarkerEdgeColor', colors_curves{i}, ...
        'MarkerFaceColor', colors_curves{i}, ...
        'DisplayName', names{i});
    end

    % --- stile assi ---
    xlim([x_start x_end]);
    ylim([-3, 103]);
   

    xticks(-1:0.2:1);
   y_ticks =0+20:20:100;  % i valori dei tick
yticks(y_ticks);                           % imposta i tick
yticklabels(arrayfun(@(x) sprintf('%d%%', x), y_ticks, 'UniformOutput', false));  % aggiunge il simbolo %


    set(ax,'FontSize',12,'Box','on','Layer','top','LineWidth',2);

    % --- titolo subplot ---
    parts = split(folder_field, '_');
    num1 = parts{end-1};
    num2 = parts{end};
    delta_value = [num1 '.' num2];

    

    % --- rimozione etichette ---
    if k < nFigs
        ax.XTickLabel = [];
    else
        xlabel('Mc correction');
        lgd = legend('Orientation','horizontal');
        lgd.Location = 'southoutside';
        lgd.NumColumns = 6;
        lgd.FontSize = 11;
    end
   
        ylabel(['\DeltaMc = ' delta_value]);
    
end


%--- SALVA FIGURA ---
fig_name = fullfile(base_folder, ['SR_vertical_', time_window, '.tiff']);
print(fig, fig_name, '-dtiff', '-r800');
close(fig);
fprintf('Saved figure: %s\n', fig_name);

end

function plot_relaive_error_vertical(Statistics, time_window, base_folder, formatted_time, allowed_suffix, SOGLIA_DI_PLOT)
% PLOT_B_VERTICAL - Plotta le curve dei b-value verticali per i blocchi DelMc
%
% Inputs:
%   Statistics    - struct contenente le statistiche dei vari DelMc
%   time_window   - stringa della finestra temporale (es: '0_6_hours')
%   base_folder   - cartella dove salvare la figura
%   allowed_suffix - cell array dei suffissi DelMc da considerare (default: {'0_00','0_10','0_20','0_40','1_00'})

if nargin < 6
    allowed_suffix = {'0_00','0_10','0_20','0_50'};
end

% --- OTTIENI LISTA DEI BLOCCHI DELMC ---
all_names = fieldnames(Statistics);
folder_names = {};
for i = 1:numel(all_names)
    for j = 1:numel(allowed_suffix)
        if endsWith(all_names{i}, allowed_suffix{j})
            folder_names{end+1} = all_names{i};
        end
    end
end

nFigs = length(folder_names);

% --- FIGURA VERTICALE ---
fig = figure('Units','inches','Position',[1 1 5 10]);
t = tiledlayout(nFigs,1);
t.TileSpacing = 'none';
t.Padding = 'none';
sgtitle(sprintf('Relative error % (%s)', formatted_time), 'FontSize', 14, 'FontWeight', 'bold');  % <-- titolo generale

for k = 1:nFigs
    folder_field = folder_names{k};
    S = Statistics.(folder_field);
   % Prendi solo i campi che hanno SR_perc
   % Crea la tabella con la colonna di correction
ER_table_ = table();

% Aggiungi le colonne SR_perc direttamente
fields = fieldnames(S);
for jj = 1:numel(fields)
    tbl = S.(fields{jj});
    if isfield(tbl, 'ER_perc')
         ER_array = tbl.ER_perc{:,:};   % {:,:} converte la tabella in array
        ER_table_.(fields{jj}) = ER_array';
    end
end
    ER_table_.correction  = (-1:0.1:1)'
   
   

    ax = nexttile; hold on;

    % --- bande ---
    x_start = -1.05;
    x_end   = 1.05;
    step    = 0.1;
    y_limits = [-103,103];

    colors_patch = [0.9 0.9 0.9; 1 1 1];
    band_idx = 1;
    for x = x_start:step:x_end-step
        patch([x x+step x+step x], ...
            [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
            colors_patch(band_idx,:), ...
            'EdgeColor','none', 'HandleVisibility','off');
        band_idx = 3 - band_idx;
    end

    % --- errorbar curves ---
     colors_curves = {'#C00000', '#414487', '#006600', '#7030A0', '#FF9900', '#000000'};
    names = {'b^{+}','b^{-}','b^{abs}','b^{++}','b^{inc}','b^{aki}'};
    offsets = [-0.03,-0.02,-0.01,0,0.01,0.02];
    labels_main = {'vde_positive','vde_negative','vde_absolute','more_positive','more_incomplete','aki'};

    for i = 1:numel(labels_main)
        mfield = ['B_table_', labels_main{i}];
       
         x = ER_table_.correction + offsets(i);
    y = ER_table_.(mfield);

    % --- line connecting the points (dashed) ---
    plot(x, y, ':', 'Color', colors_curves{i}, 'LineWidth', 1.2, 'HandleVisibility','off');

    % --- scatter markers on top ---
    scatter(x, y, 30, ...
        'MarkerEdgeColor', colors_curves{i}, ...
        'MarkerFaceColor', colors_curves{i}, ...
        'DisplayName', names{i});
    end
     yline(0,':k','LineWidth',1.5,'HandleVisibility','off');

    % --- stile assi ---
    xlim([x_start x_end]);
    ylim([-20, 20]);
   

    xticks(-1:0.2:1);
   y_ticks =-20+5:5:15;  % i valori dei tick
yticks(y_ticks);                           % imposta i tick
yticklabels(arrayfun(@(x) sprintf('%d%%', x), y_ticks, 'UniformOutput', false));  % aggiunge il simbolo %


    set(ax,'FontSize',12,'Box','on','Layer','top','LineWidth',2);

    % --- titolo subplot ---
    parts = split(folder_field, '_');
    num1 = parts{end-1};
    num2 = parts{end};
    delta_value = [num1 '.' num2];

    

    % --- rimozione etichette ---
    if k < nFigs
        ax.XTickLabel = [];
    else
        xlabel('\DeltaM_{mcur}');
        lgd = legend('Orientation','horizontal');
        lgd.Location = 'southoutside';
        lgd.NumColumns = 6;
        lgd.FontSize = 11;
    end
   
        ylabel(['\DeltaM_{min} = ' delta_value]);
    
end


%--- SALVA FIGURA ---
fig_name = fullfile(base_folder, ['ER_vertical_', time_window,'_', num2str(SOGLIA_DI_PLOT * 100), '.tiff']);
print(fig, fig_name, '-dtiff', '-r800');
close(fig);
fprintf('Saved figure: %s\n', fig_name);

end

