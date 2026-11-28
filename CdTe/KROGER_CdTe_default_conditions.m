function [conditions, defects] = KROGER_CdTe_default_conditions(T_list, database_file)
% A complete, non-interactive KROGER problem for CdTe with the Intuon native
% defects (CdTe_Intuon_natives.mat), for scripts and tests that need a
% standard CdTe calculation:
%   - bands, densities of states, site densities and phonon temperature from
%     KROGER_Set_CdTe_Material_Conditions
%   - Te-rich chemical potentials, T-independent (mu_Te = 0,
%     mu_Cd = mu_CdTe = -1.39 eV; Cd_Te_CdTe_chem_potentials_from_conditions)
%   - Fermi-Dirac carriers, no self-trapped holes, quantum vibrational
%     entropy, no doping, fixed defects or fixed elements, full quench to 300 K
% database_file: defect database (.mat with the struct defects); a bare
% file name is looked up in this folder; default CdTe_Intuon_natives.mat.
% T_list: equilibrium temperatures (K); default 1173.
if nargin < 1
    T_list = 1173;
end
if nargin < 2 || isempty(database_file)
    database_file = 'CdTe_Intuon_natives.mat';
end
here = fileparts(mfilename('fullpath'));
conditions = KROGER_physical_constants();
S = load(local_path(here, database_file));
defects = S.defects;

%% temperatures and calculation settings
conditions.T_equilibrium = T_list;
conditions.num_T_equilibrium = numel(T_list);
conditions.kBT_equilibrium = conditions.kB*T_list;
conditions.T_fullquench = 300;
conditions.kBT_fullquench = conditions.kB*conditions.T_fullquench;
conditions.fullquench_EF_search_step_divisor = 5;
conditions.T_dep_bands_flag = 'On';
conditions.Boltz_or_FD_flag = 'FD';
conditions.vib_ent_flag = 'Quantum';
conditions.site_blocking_flag = 'Off';
conditions.sth_flag = 0;
conditions.search_method_quiet_flag = 'On';
conditions.Ef_mu_guesses_supplied_flag = 'Off';
conditions.num_elements = defects.num_elements;
% host crystal for calc_stoich: Cd on site 1, Te on site 2 of num_sites
conditions.host_element_names = {'Cd', 'Te'};
conditions.host_element_sites = {1, 2};

%% material: bands, DOS, sites, phonon temperature (shared CdTe script)
% the script in this folder, by its full path: an older copy of the same
% name in examples/ (used by KROGER_Run_Example_Master_Script) would
% otherwise be run whenever examples/ is the current folder or comes first
% on the path
run(fullfile(here, 'KROGER_Set_CdTe_Material_Conditions.m'))

%% chemical potentials: Te-rich
conditions.T_dep_matrix_mu_flag = 'Off';
conditions.mu_conditions_flag = 'Te-rich';
conditions.mu_CdTe = -1.39;
[mu_Cd, mu_Te] = Cd_Te_CdTe_chem_potentials_from_conditions(conditions);
iCd = find(strcmp(cellstr(defects.element_names), 'Cd'));
iTe = find(strcmp(cellstr(defects.element_names), 'Te'));
conditions.muT_equilibrium = zeros(conditions.num_T_equilibrium, defects.num_elements);
conditions.muT_equilibrium(:, iCd) = mu_Cd(:);
conditions.muT_equilibrium(:, iTe) = mu_Te(:);

%% doping, fixed defects and fixed elements: none
conditions.Nd = 0;
conditions.Na = 0;
conditions.fixed_defects = zeros(defects.num_defects, 1);
conditions.num_fixed_defects = 0;
conditions.T_dep_fixed_defect_flag = 'Off';
conditions.fixed_defects_concentrations = 0;
conditions.fixed_conc_flag = zeros(1, defects.num_elements);
conditions.fixed_conc_values = zeros(1, defects.num_elements);
conditions.num_fixed_elements = 0;
conditions.indices_of_fixed_elements = [];
end


function path = local_path(here, database_file)
% a bare file name is taken from this material's folder
path = database_file;
hasFolder = ~isempty(fileparts(database_file));
if ~hasFolder
    path = fullfile(here, database_file);
end
end
