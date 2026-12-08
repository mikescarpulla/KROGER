function [conditions, defects, rxns] = D3RP_Ga2O3_setup()
% The beta-Ga2O3 KROGER.D3RP1D problem: physical constants, the defect and reaction
% databases, and the D3RP_Ga2O3_Set_* scripts (material, thermo, kinetic,
% geometry and surfaces) followed by the default solver controls.  Used by
% D3RP_Ga2O3_Master_Script, the kinetic-SQ Ga2O3 script and the examples;
% change a scenario by editing the Set scripts or the returned conditions.
here = fileparts(mfilename('fullpath'));
conditions = KROGER_physical_constants();
conditions.defect_db_fname = 'Ga2O3_D3RP_defects_12082026.mat';
conditions.rxns_db_fname = 'Ga2O3_D3RP_rxns_12082026.mat';
defects = defects_db_load(fullfile(here, conditions.defect_db_fname));
D3RP_Ga2O3_Set_Material_Conditions
D3RP_Ga2O3_Set_Thermo_Conditions
D3RP_Ga2O3_Set_Kinetic_Conditions
D3RP_Ga2O3_Set_Geometry_BC
D3RP_Set_Solver_Defaults
rxns = rxns_load(fullfile(here, conditions.rxns_db_fname), defects, conditions);
end
