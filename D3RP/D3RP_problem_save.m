function D3RP_problem_save(file, problem)
% Saves a D3RP problem definition (D3RP_problem_from_conditions.m) as a
% plain-text JSON file (kroger_json_write.m), to be edited in any text
% editor and run with D3RP_problem_run.m (MATLAB) or pykroger.d3rp.problem
% (Python, the same file).  Sections: material, kinetics, layers,
% boundary_conditions, initial_conditions, mesh, solver_settings, other and
% stages (D3RP_problem_sections.m); every field keeps its conditions name.
% Numbers that JSON cannot hold are written as "NaN", "Inf" and "-Inf".
% Index fields (carrier_site_index, ...) are 1-based, as in MATLAB.
if ~isfield(problem, 'format')
    problem.format = 'KROGER D3RP problem 1';
end
kroger_json_write(file, problem, {'init_user_C'});
end
