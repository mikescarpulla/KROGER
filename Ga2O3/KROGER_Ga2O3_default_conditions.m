function [conditions, defects] = KROGER_Ga2O3_default_conditions(T_list, database_file)
% A complete, non-interactive KROGER problem for beta-Ga2O3 (Varley Gen-2
% database), for scripts and tests that need a standard Ga2O3 calculation:
%   - bands, densities of states, site densities and phonon temperature from
%     KROGER_Set_Ga2O3_Material_Conditions
%   - mu_Ga and mu_O of Ga2O3 in O2 at 1 atm (Ga_O_Ga2O3_chem_potentials_from_conditions,
%     needs the G thermochemistry functions); every impurity absent (mu = -30 eV)
%   - Fermi-Dirac carriers with self-trapped holes, quantum vibrational
%     entropy, no fixed defects or elements, full quench to 300 K
% database_file: defect database (.mat with the struct defects); a bare
% file name is looked up in this folder; default Ga2O3_Varley_all_defects_new_092724.mat.
% T_list: equilibrium temperatures (K); default 2100:-200:500.
if nargin < 1
    T_list = 2100:-200:500;
end
if nargin < 2 || isempty(database_file)
    database_file = 'Ga2O3_Varley_all_defects_new_092724.mat';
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
conditions.sth_flag = 1;
conditions.E_relax_sth1 = 0.52;
conditions.E_relax_sth2 = 0.53;
conditions.search_method_quiet_flag = 'On';
conditions.Ef_mu_guesses_supplied_flag = 'Off';
conditions.num_elements = defects.num_elements;
% host crystal for calc_stoich: Ga on sites 1-2, O on sites 3-5 of num_sites
conditions.host_element_names = {'Ga', 'O'};
conditions.host_element_sites = {[1 2], [3 4 5]};

%% material: bands, DOS, sites, phonon temperature (shared Ga2O3 script)
KROGER_Set_Ga2O3_Material_Conditions

%% chemical potentials: Ga2O3 in O2 at 1 atm, impurities absent
conditions.T_dep_matrix_mu_flag = 'On';
conditions.mu_conditions_flag = 'O2-1atm';
conditions.P_units = 'atm';
conditions.P_tot = 1;
[mu_Ga, mu_O] = Ga_O_Ga2O3_chem_potentials_from_conditions(conditions);
iGa = find(strcmp(cellstr(defects.element_names), 'Ga'));
iO = find(strcmp(cellstr(defects.element_names), 'O'));
conditions.muT_equilibrium = -30*ones(conditions.num_T_equilibrium, defects.num_elements);
conditions.muT_equilibrium(:, iGa) = mu_Ga(:);
conditions.muT_equilibrium(:, iO) = mu_O(:);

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
