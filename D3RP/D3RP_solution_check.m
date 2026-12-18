function rows = D3RP_solution_check(D3RP_sol, conditions, defects, rxns, precips)
% Re-checks a saved result of KROGER.D3RP1D or KROGER.D3RP1D_TD with the
% conditions, databases and precipitates (optional) it was run with: rebuilds
% the model and the contact conditions, runs the post-run solution checks
% (D3RP_solution_check_run.m), prints the summary and returns the table (the
% result is not changed).
%   rows = D3RP_solution_check(D3RP_sol, conditions, defects, rxns)
% pyKROGER: pykroger.d3rp.solution_check.check_solution.
if nargin < 5
    precips = [];
end
[defects, rxns, layer_databases] = D3RP_layer_database_resolve(conditions, defects, rxns);
setup = D3RP_build_model(conditions, defects, rxns, precips, layer_databases);
model = setup.model;
E_ref = D3RP_sol.E_ref;
EF_left = E_ref;
EF_right = E_ref;
if isfield(D3RP_sol, 'layer_EF_bulk') && ~isempty(D3RP_sol.layer_EF_bulk)
    EF_left = D3RP_sol.layer_EF_bulk(1);
    EF_right = D3RP_sol.layer_EF_bulk(end);
end
% position-dependent bands of a layered wafer (D3RP_band_profile.m) on the
% nodes of the last profile
hasProfiles = isfield(D3RP_sol, 'prof') && ~isempty(D3RP_sol.prof);
if hasProfiles
    mesh = D3RP_mesh_from_nodes(D3RP_sol.prof(end).x_um'*1e-4, conditions);
    model = D3RP_attach_band_profile(model, conditions, mesh);
end
bcL = D3RP_contact_surface_bc(model, conditions, defects, 'left', E_ref, EF_left);
bcR = bcL;
isSymmetric = isfield(D3RP_sol, 'symmetric') && D3RP_sol.symmetric;
if ~isSymmetric
    bcR = D3RP_contact_surface_bc(model, conditions, defects, 'right', E_ref, EF_right);
end
rows = D3RP_solution_check_run(D3RP_sol, model, conditions, defects, bcL, bcR);
fprintf('%s\n', D3RP_solution_check_format(rows));
end
