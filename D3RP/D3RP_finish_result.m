function D3RP_sol = D3RP_finish_result(D3RP_sol, sol, conditions, defects, setup, symmetric, bcL, bcR)
% Initial state, surface conditions and solver statistics of a run of
% KROGER.D3RP1D or KROGER.D3RP1D_TD (computed results, stored once here);
% prints the summary, and runs the post-run solution checks.
D3RP_sol.E_ref = setup.E_ref;
D3RP_sol.c_bulk_init = setup.cbulk;
D3RP_sol.c_bulk_T_init = setup.c_bulk_T_init;
D3RP_sol.symmetric = symmetric;
% bulk state of every layer of a layered wafer (conditions.layers)
if isfield(setup, 'layer_bulk') && ~isempty(setup.layer_bulk)
    D3RP_sol.layer_c_bulk = setup.layer_bulk.c;
    D3RP_sol.layer_EF_bulk = setup.layer_bulk.EF;
end
D3RP_sol.EFs_left = bcL.EFs;
D3RP_sol.EFs_right = bcR.EFs;
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
if isEFFree
    % the surface Fermi level is an unknown: its value at every output time,
    % and the final one
    D3RP_sol.EFs_left_t = sol.EFs_left_t;
    D3RP_sol.EFs_left = sol.EFs_left_t(end);
end
D3RP_sol.mu_surface_left = bcL.mu;
D3RP_sol.mu_surface_right = bcR.mu;
% solver statistics
D3RP_sol.nsteps = sol.nsteps;
D3RP_sol.nrejected = sol.nrejected;
D3RP_sol.nfailed = sol.nfailed;
D3RP_sol.full_newton_retries = sol.full_newton_retries;
D3RP_sol.n_positivity_retries = sol.n_positivity_retries;
D3RP_sol.n_factorizations = sol.n_factorizations;
D3RP_sol.nodes_inserted = sol.nodes_inserted;
D3RP_sol.nodes_removed = sol.nodes_removed;
D3RP_sol.step_stats = sol.step_stats;
D3RP_sol.wall_time = sol.wall_time;
fprintf('Done: %d steps (%d rejected, %d Newton failures, %d full-Newton retries), %.1f s\n', sol.nsteps, sol.nrejected, sol.nfailed, sol.full_newton_retries, sol.wall_time);
% atoms held by sheet species (conditions.interfaces,
% D3RP_interface_reactions_build.m) count in the element totals
if isfield(D3RP_sol, 'interface_states') && isfield(D3RP_sol.interface_states, 'sheet_element_totals_cm2') && ~isempty(D3RP_sol.interface_states.sheet_element_totals_cm2)
    D3RP_sol.element_totals = D3RP_sol.element_totals + D3RP_sol.interface_states.sheet_element_totals_cm2;
end
hasGrowthEl = isfield(conditions, 'growth_element') && ~isempty(conditions.growth_element);
if hasGrowthEl
    fprintf('Front surface advanced %.3f nm (%s conservation)\n', D3RP_sol.growth_L_nm(end), conditions.growth_element);
end
for k = 1:numel(conditions.fixed_element_names)
    kel = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
    N_el = D3RP_sol.element_totals(kel, :);
    isNone = abs(N_el(1)) < 1;   % (cm^-2) none at the start but round-off
    if isNone
        fprintf('%s total: %.2e cm-2 (none at the start)\n', conditions.fixed_element_names{k}, N_el(end));
    else
        fprintf('%s total changed by %.2e (relative)\n', conditions.fixed_element_names{k}, abs(N_el(end)/N_el(1) - 1));
    end
end
% Schottky reverse leakage of every stored profile (post-processing)
D3RP_sol = D3RP_schottky_leakage_result(D3RP_sol, conditions, setup.model);
% post-run solution checks: a pass/fail table in D3RP_sol.checks, printed
% (D3RP_solution_check_run.m)
D3RP_sol.checks = D3RP_solution_check_run(D3RP_sol, setup.model, conditions, defects, bcL, bcR);
fprintf('%s\n', D3RP_solution_check_format(D3RP_sol.checks));
end
