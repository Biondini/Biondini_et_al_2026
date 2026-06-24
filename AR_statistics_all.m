%% Parametri generali
clear
clc
delmc_values = {'0.00','0.10','0.20','0.30','0.40','0.50','0.70','1.00'};
time_window = '0_6_hours';  % sottocartella

b_ref = 1;  % riferimento b-value
Statistics = struct();

for d = 1:numel(delmc_values)
    delmc_str = delmc_values{d};
    folder_path = fullfile(pwd,'Results', 'Sequence_M6_3D_ter_025', ['DelMc_', delmc_str], time_window);

    % Lista dei file da caricare
    file_list = { ...
        'B_table_vde_positive.xlsx', ...
        'B_table_vde_negative.xlsx', ...
        'B_table_vde_absolute.xlsx', ...
        'B_table_more_positive.xlsx', ...
        'B_table_more_incomplete.xlsx', ...
        'B_table_aki.xlsx',...
        'B_std_boot_mean_table.xlsx',...
        'B_mean_table.xlsx'};

    BTables = struct();
    for k = 1:numel(file_list)
        file_name = file_list{k};
        file_path = fullfile(folder_path, file_name);

        if exist(file_path,'file')
            T = readtable(file_path);
            [~, name_no_ext, ~] = fileparts(file_name);
            BTables.(name_no_ext) = T;
            fprintf('Loaded table: %s from DelMc_%s\n', file_name, delmc_str);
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

        delmc_field = ['DelMc_', strrep(delmc_str, '.', '_')];

        % Se è una tabella speciale, la salvo intera
        if any(strcmp(tbl_name, {'B_std_boot_mean_table', 'B_mean_table'}))
            Statistics.(delmc_field).(tbl_name) = tbl;  % tutta la tabella
        else
            % altrimenti calcolo statistiche normalmente
            tbl_mean = mean(tbl, "omitnan");
            ER_perc = Relative_errore_perc(tbl_mean, b_ref);
            SR_perc = success_rate(tbl);
            AbsErr_table = absolute_error(tbl, b_ref);
            Score_tbl = performance_score(tbl, b_ref);

            Statistics.(delmc_field).(tbl_name).mean = tbl_mean;
            Statistics.(delmc_field).(tbl_name).ER_perc = ER_perc;
            Statistics.(delmc_field).(tbl_name).SR_perc = SR_perc;
            Statistics.(delmc_field).(tbl_name).AbsErr = AbsErr_table;
            Statistics.(delmc_field).(tbl_name).PerformanceScore = Score_tbl;
        end
    end

    % --- CREA LA VARIABILE NEL WORKSPACE BASE ---
    assignin('base', delmc_field, Statistics.(delmc_field));
end

%%
% --- OTTIENI LISTA DEI BLOCCHI DELMC ---
all_names = fieldnames(Statistics);

allowed_suffix = {'0_00','0_10','0_20','0_40','1_00'};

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

for k = 1:nFigs
    folder_field = folder_names{k};
    S = Statistics.(folder_field);

    % ⚠️ Ora le tabelle si chiamano così:
    B_table  = S.B_mean_table;
    B_errors = S.B_std_boot_mean_table;

    ax = nexttile; hold on;

    % --- bande ---
    x_start = -1.05;
    x_end   = 1.05;
    step    = 0.1;
    y_limits = [0.7,1.3];

    colors_patch = [0.9 0.9 0.9; 1 1 1];
    band_idx = 1;

    for x = x_start:step:x_end-step
        patch([x x+step x+step x], ...
            [y_limits(1) y_limits(1) y_limits(2) y_limits(2)], ...
            colors_patch(band_idx,:), ...
            'EdgeColor','none',...
             'HandleVisibility','off');
        band_idx = 3 - band_idx;
    end

    % --- errorbar curves ---
    colors_curves = {[1, 0, 0.2], [0, 0.2, 1], [0.2, 0.8, 0.4], ...
        [0.6, 0.2, 0], [0.8, 0, 1], [0, 0, 0]};
    names = {'b^{+}','b^{-}','b^{abs}','b^{++}','b^{inc}','b^{aki}'};
    offsets = [-0.03,-0.02,-0.01,0,0.01,0.02];

    labels_main = {'vde_positive','vde_negative','vde_absolute',...
        'more_positive','more_incomplete','aki'};

    for i = 1:numel(labels_main)
        mfield = ['B_', labels_main{i}, '_mean'];
        efield = ['B_std_boot_', labels_main{i}, '_mean'];

        errorbar( ...
            B_table.Correction + offsets(i), ...
            B_table.(mfield), ...
            B_errors.(efield), ...
            's-', ...
            'Color', colors_curves{i}, ...
            'MarkerFaceColor', colors_curves{i}, ...
            'MarkerSize', 1.5, ...
            'LineWidth', 1.5, ...
            'DisplayName', names{i});
    end

    % --- stile assi ---
    xlim([x_start x_end]);
    ylim(y_limits);
    yline(1,':k','LineWidth',1.5,'HandleVisibility','off');

    xticks(-1:0.2:1);
    yticks(y_limits(1)+0.1:0.1:y_limits(2));
    set(ax,'FontSize',11,'Box','on','Layer','top','LineWidth',1.4);

    % --- titolo subplot ---
    parts = split(folder_field, '_');

    num1 = parts{end-1};
    num2 = parts{end};

    delta_value = [num1 '.' num2];

    text(ax, -1.02, y_limits(2)-0.13, ['\DeltaMc = ' delta_value], ...
        'FontSize', 12, 'FontWeight', 'bold', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'BackgroundColor','white', ...
        'EdgeColor','black', ...
        'Margin',2);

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
    if k == 3
        ylabel('b-value');
    end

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
    SR_perc = sum(~isnan(tbl{:,:}), 1) / nRows * 100;  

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

