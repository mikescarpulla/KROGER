function materials = KROGER_materials()
% The materials the KROGER GUI (KROGER_gui) knows, one entry per material.
% This file is the one place where a material is connected to the GUI: to
% add one, write its setup functions in its own folder and add an entry
% here.  Every entry holds names only (folders, functions, files), no data:
%   name                 shown in the GUI
%   folders              folders (relative to the KROGER folder) added to the path
%   equilibrium_setup    function [conditions, defects] = f(T_list, database_file)
%                        returning a complete 0D KROGER problem
%   default_database     defect database of the 0D problem (in folders{1})
%   default_T            default equilibrium temperatures (a MATLAB expression)
%   group_names, group_patterns   default defect groups (regular expressions
%                        on the defect names, defect_groups_from_patterns)
%   variables            material-specific inputs that need more than one field
%                        changed, usable as a single setting or as a loop
%                        variable; struct array with name, units, apply (function
%                        conditions = f(conditions, defects, value)), default_value
%                        and default_values (MATLAB expressions)
%   kinetic_setup        function [conditions, defects, rxns(, precips)] = f()
%                        for KROGER.SQ, KROGER.DK and KROGER.D3RP1D; '' = none
%   ambient_mu_function  ambient of the kinetic codes (D3RP_surface_bc);
%                        '' = the one set by kinetic_setup
%   ambient_description  what the ambient value is (shown in the GUI)
%   default_ambient      default ambient value (a MATLAB expression)
%   closed_element_names elements that cannot leave or enter through surfaces
%                        in the kinetic codes, and closed_element_totals (cm^-3)
%   dbt_params           function returning the dbt optics params of the
%                        material (illumination in KROGER.DK); '' = none
materials = struct([]);

%% beta-Ga2O3
entry.name = 'beta-Ga2O3';
entry.folders = {'Ga2O3', 'D3RP'};
entry.equilibrium_setup = 'KROGER_Ga2O3_default_conditions';
entry.default_database = 'Ga2O3_Varley_all_defects_new_092724.mat';
entry.default_T = '2100:-200:500';
entry.group_names = {'V_Ga', 'V_Ga-V_O', 'V_O'};
entry.group_patterns = {'^V_\{Ga[^-]*$', '^V_\{Ga.*-.*V_\{O', '^V_\{O[^-]*$'};
entry.variables = struct('name', {'pO2'}, 'units', {'atm'}, 'apply', {'KROGER_Ga2O3_set_pO2'}, 'default_value', {'1'}, 'default_values', {'logspace(-8, 0, 5)'});
entry.kinetic_setup = 'D3RP_Ga2O3_setup';
entry.ambient_mu_function = 'D3RP_Ga2O3_ambient_mu';
entry.ambient_description = 'pO2 of the ambient (atm)';
entry.default_ambient = '1';
entry.closed_element_names = {'Sn'};
entry.closed_element_totals = 1e18;
entry.dbt_params = '';
materials = local_add(materials, entry);

%% CdTe
entry.name = 'CdTe';
entry.folders = {'CdTe', 'D3RP'};
entry.equilibrium_setup = 'KROGER_CdTe_default_conditions';
entry.default_database = 'CdTe_Intuon_natives.mat';
entry.default_T = '1173';
entry.group_names = {};
entry.group_patterns = {};
entry.variables = struct('name', {'[Te]/([Te]+[Cd])'}, 'units', {''}, 'apply', {'KROGER_CdTe_set_stoichiometry'}, 'default_value', {'0.5'}, 'default_values', {'0.5 + (-2:2)*1e-5'});
entry.kinetic_setup = 'CdTe_kinetic_setup';
entry.ambient_mu_function = 'D3RP_constant_ambient_mu';
entry.ambient_description = '[mu_Cd mu_Te] of the ambient (eV)';
entry.default_ambient = '[-0.9 0]';
entry.closed_element_names = {};
entry.closed_element_totals = [];
entry.dbt_params = 'CdTe_dbt_params';
materials = local_add(materials, entry);
end


function materials = local_add(materials, entry)
if isempty(materials)
    materials = entry;
else
    materials(end+1) = entry;
end
end
