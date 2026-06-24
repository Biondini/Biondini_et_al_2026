% simulate catalogs
clear 
close all
clc
work_folder = pwd();
work_save_folder = fullfile(work_folder, 'Catalogues');
if ~exist(work_save_folder, 'dir')
    mkdir(work_save_folder);
end
%%
% 3- days M6:
catalog_folder = "Sequence_M6_3D_ter_025_mod_ok_M_reject_OK_ranged";
save_catalogs_path = fullfile(work_save_folder, catalog_folder);
params.beta = log(10) * 1.0;   % b=1.0
params.alpha = params.beta*1.22;    % alpha = beta
params.K = 0.0005;               % Moderatamente produttivo
params.c = 0.001;              % 1.44 minuti
params.p = 1.1;                %>1
params.G = 4.5;
params.H = 0.75;
params.amu = 1;
params.sigma_mc = 0.25;
params.sig_m = 0.25;
params.mainshock_mag = 6;
params.mainshock_time = 0;
params.Time_extent = 3;
params.MaxNumEvents = 1000000;
params.N_aftershock_mainshock = 70000;
params.save_catalogs_path=save_catalogs_path;
params.num_simulations=10000;
params.Check_time = 0.5;
params.N_min_check = 821;
params.N_max_check = 2465;
params.Mmax = [];
simulate_sequence_catalogues(params)
%%
 
% 3- days M7:
catalog_folder = "Sequence_M7_3D_ter_025_mod_ok_M_reject_OK_ranged";
save_catalogs_path = fullfile(work_save_folder, catalog_folder);
params.beta = log(10) * 1.0;   % b=1.0
params.alpha = params.beta*1.25;    % alpha = beta
params.K = 0.0005;               % Moderatamente produttivo
params.c = 0.001;              % 1.44 minuti
params.p = 1.1;                %>1
params.G = 4.5;
params.H = 0.75;
params.amu = 1;
params.sigma_mc = 0.25;
params.sig_m = 0.25;
params.mainshock_mag = 7;
params.mainshock_time = 0;
params.Time_extent = 3;
params.MaxNumEvents = 1000000;
params.N_aftershock_mainshock = 150000;
params.save_catalogs_path=save_catalogs_path;
params.num_simulations=10000;
params.Check_time = 0.5;
params.N_min_check = 2113;
params.N_max_check = 6339;
params.Mmax = [];
simulate_sequence_catalogues(params)


%% Baackground 365 days

% catalog_folder = "background_365_0_25_ttest";
% save_catalogs_path = fullfile(work_save_folder, catalog_folder);
% params.Time_extent=30;
% params.Mmax=5;
% params.beta=log(10) * 1.0;
% params.K=0.0005;
% params.alpha=params.beta*1.23;
% params.p=1.1;
% params.c=0.01;
% params.MaxNumEvents=1000000;
% params.N_min_check=12000;
% params.N_max_check=20000;
% params.save_catalogs_path=save_catalogs_path;
% params.G=4.5;
% params.H=0.75;
% params.sigma_mc=0.25;
% params.sig_m=0.25;
% params.amu=0.9;
% params.max_event_to_stop=500000;
% params.num_simulations=10000;
% params.N_background=65000;
% params.Mmin=0;
% simulate_background_mixed_catalogues(params)
% pause(30)

% system('shutdown /h'); 

%% Baackground 30 days
catalog_folder = "background_30_0_25_ttest_130_OK";
save_catalogs_path = fullfile(work_save_folder, catalog_folder);
params.Time_extent=30;
params.Mmax=5;
params.Mmin=0;
params.beta=log(10) * 1.3;
params.K=0.0005;
params.alpha=params.beta*1.23;
params.p=1.1;
params.c=0.01;
params.MaxNumEvents=1000000;
params.N_min_check=1200;
params.N_max_check=2000;
params.save_catalogs_path=save_catalogs_path;
params.G=4.5;
params.H=0.75;
params.sigma_mc=0.25;
params.sig_m=0.25;
params.amu=0.9;
params.max_event_to_stop=50000;
params.num_simulations=10000;
params.N_background=12000;

simulate_background_mixed_catalogues(params)
%%
%% Baackground 30 days
catalog_folder = "background_30_0_25_ttest_100_OK";
save_catalogs_path = fullfile(work_save_folder, catalog_folder);
params.Time_extent=30;
params.Mmax=5;
params.Mmin=0;
params.beta=log(10) * 1;
params.K=0.0005;
params.alpha=params.beta*1.23;
params.p=1.1;
params.c=0.01;
params.MaxNumEvents=1000000;
params.N_min_check=1200;
params.N_max_check=2000;
params.save_catalogs_path=save_catalogs_path;
params.G=4.5;
params.H=0.75;
params.sigma_mc=0.25;
params.sig_m=0.25;
params.amu=0.9;
params.max_event_to_stop=50000;
params.num_simulations=10000;
params.N_background=8000;

simulate_background_mixed_catalogues(params)

%%

catalog_folder = "background_30_0_25_ttest_070_OK";
save_catalogs_path = fullfile(work_save_folder, catalog_folder);
params.Time_extent=30;
params.Mmax=5;
params.Mmin=0;
params.beta=log(10) * 0.7;
params.K=0.0005;
params.alpha=params.beta*1.23;
params.p=1.1;
params.c=0.01;
params.MaxNumEvents=1000000;
params.N_min_check=1200;
params.N_max_check=2000;
params.save_catalogs_path=save_catalogs_path;
params.G=4.5;
params.H=0.75;
params.sigma_mc=0.25;
params.sig_m=0.25;
params.amu=0.9;
params.max_event_to_stop=50000;
params.num_simulations=10000;
params.N_background=6000;

simulate_background_mixed_catalogues(params)
pause(30)

% system('shutdown /h'); 