function [conditions, defects, rxns] = ex_Ga2O3_D3RP_setup()
% beta-Ga2O3 problem of D3RP: its defect and reaction databases and
% the four Set scripts (material, thermo, kinetic, geometry/solver).
root = ex_paths();
d3 = fullfile(root, 'D3RP');
conditions = struct();
conditions = ex_constants(conditions);
defects = defects_db_load(fullfile(d3, 'Ga2O3_D3RP_defects_11262026.mat'));
D3RP_Ga2O3_Set_Material_Conditions
D3RP_Ga2O3_Set_Thermo_Conditions
D3RP_Ga2O3_Set_Kinetic_Conditions
D3RP_Ga2O3_Set_Geometry_BC
D3RP_Set_Solver_Defaults
conditions.solver.verbose = 0;
rxns = rxns_load(fullfile(d3, 'Ga2O3_D3RP_rxns_11262026.mat'), defects, conditions);
end
