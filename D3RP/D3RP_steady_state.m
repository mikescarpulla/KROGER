function [Y, vR, Z, info] = D3RP_steady_state(model, conditions, defects, mesh, bcL, bcR, Y0, drives)
% Steady state of a wafer under constant drive: the 1D.SS solver
% (solver_names.m) of KROGER.D3RP1D_TD with conditions.steady_state.
% The steady state solves the residual of the time integration
% (D3RP_assemble.m) with no time terms (a0 = 0, no history): transport,
% reactions, Poisson, the contacts and the external circuit (bias V through
% the series resistance) with the light's generation, all at the drive of
% the start of the run (D3RP_bias_voltage(conditions, 0),
% D3RP_light_cell_generation(conditions, mesh, 0)).
% Without time terms the reaction rows of the immobile species (D_depth = 0)
% at a node are linearly dependent whenever a combination of them is
% conserved by every reaction (e.g. the occupancy of a trap: X+ + X0).  Each
% such law (D3RP_conservation_laws.m) replaces the row of one of its species
% (its pivot) by sum_i l_i c_i = the same sum in the starting state, so the
% steady state keeps the amounts of the start; a combination of mobile
% species that no surface exchanges is held as its amount in the wafer.  A
% species no reaction touches (e.g. a defect frozen by
% conditions.frozen_processes) is its own law and stays as it starts.
% Solution path (conditions.solver.steady_state_*; steady_state_method
% 'continuation' or 'pseudo-transient' starts at step 2 or 3):
%  1. Newton on the steady residual at the full drive from the start;
%  2. if that fails, continuation: the drive goes from that of the start
%     (its voltage vR0 and no generation) to the full drive in steps of a
%     fraction lambda, each solved by Newton from the last one; the step
%     doubles after an easy solve and halves after a failure;
%  3. if the continuation stalls, pseudo-transient: the time integration
%     (D3RP_transient.m) with the bias ramped over steady_state_ramp_s and
%     held, in pieces ending at 100, 1e4, ... ramps and at
%     steady_state_time_s, with Newton tried from the end of each piece (it
%     stops at the first that converges: a time integration near a steady
%     state wastes steps on round-off).
% Interface states (conditions.interface_defects) and the sheet species of
% interfaces (conditions.interfaces) are unknowns of the steady residual:
% the total of each bin of states (the sum of its charge states) and each
% total of sheet species that the interface reactions conserve (e.g. the
% occupants of a site that the reactions only move between charge states,
% or a sheet species no reaction touches, such as the fixed dipoles of an
% interface file) is held at its start value in place of the row of its
% largest member, as the conservation laws of the bulk species are
% (local_interface_laws).  Interface reactions that move a bulk species held
% by a conservation law, a total with weights other than 1, species blocked
% at a layer boundary, an immobile capture carrier of the states,
% precipitates, surface growth and a free surface Fermi level use step 3
% directly, in one piece with no Newton check.  The tunneling feedback's energy floor (held
% fixed during a time step) is updated from each converged state until it no
% longer changes.
% Inputs as D3RP_transient.m (drives: bias, light, vR0, optional interface
% and Z0).  Returns Y (nv x J; psi/kBT, ln c), vR (units of kBT), the
% interface unknowns Z (shifted logs; empty without interface states) and
% info (method, steps, Newton iterations, the largest scaled residual).
% pyKROGER: pykroger.d3rp.steady_state
sv = conditions.solver;
c0 = sv.c_shift;
kT = conditions.kB*conditions.T_anneal;
Ystart = Y0;
cStart = exp(Y0(2:end, :));
Ystart(2:end, :) = log(cStart + c0);
y0 = Ystart(:);
floating = ~mesh.symmetric;
hasInterface = isfield(drives, 'interface') && ~isempty(drives.interface);
laws = D3RP_conservation_laws(model, mesh, bcL, bcR);
[stateLaws, statesInResidual] = local_interface_laws(drives, model, laws.weights);
stateTotals = zeros(1, 0);
if hasInterface && statesInResidual
    z0 = drives.Z0(:);
    y0 = [y0; z0];
    n0 = max(exp(z0) - c0, 0);
    stateTotals = zeros(1, numel(stateLaws));
    for k = 1:numel(stateLaws)
        stateTotals(k) = sum(n0(stateLaws{k}));
    end
end
if floating
    y0 = [y0; drives.vR0];
end
info = struct('method', '', 'lambda_steps', 0, 'newton_iterations', 0, 'failed_steps', 0, 'relative_residual', NaN, 'converged', false, 'pseudo_transient_steps', 0);
reasons = {};
if hasInterface && ~statesInResidual
    faces = drives.interface.faces;
    if ~isempty(faces) && ~isempty(faces.r_entry)
        reasons{end+1} = 'interface reactions';
    elseif ~isempty(faces) && isfield(faces, 'blocked_species') && ~isempty(faces.blocked_species)
        reasons{end+1} = 'species blocked at a layer boundary';
    else
        reasons{end+1} = 'interface states with a capture carrier that does not diffuse';
    end
end
if isfield(model, 'precips_index') && ~isempty(model.precips_index)
    reasons{end+1} = 'precipitates';
end
if isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On')
    reasons{end+1} = 'surface growth';
end
if isfield(bcL, 'EF_free') && bcL.EF_free
    reasons{end+1} = 'a free surface Fermi level';
end
info.laws = laws.names;
totals = laws.weights*cStart;
totalsGlobal = sum(totals.*repmat(mesh.V(:)', size(totals, 1), 1), 2);
for k = find(laws.is_global)
    [~, laws.node(k)] = max(cStart(laws.pivot(k), :));
end
problem = local_problem(model, conditions, mesh, bcL, bcR, laws, totals, totalsGlobal, drives, stateLaws, stateTotals, hasInterface && statesInResidual);
if ~isempty(laws.names)
    fprintf('Steady state: %d conserved combinations held at their start values: %s\n', numel(laws.names), strjoin(laws.names, '; '));
end
y = [];
method = local_setting(conditions, 'steady_state_method');
if ~any(strcmp(method, {'auto', 'continuation', 'pseudo-transient'}))
    error('conditions.solver.steady_state_method must be ''auto'', ''continuation'' or ''pseudo-transient''')
end
if strcmp(method, 'pseudo-transient')
    reasons{end+1} = 'conditions.solver.steady_state_method';
end
if isempty(reasons)
    % 1. Newton at the full drive
    converged = false;
    if strcmp(method, 'auto')
        problem = local_set_floor(problem, y0);
        [yTry, converged, it, problem] = local_solve_with_floor(problem, y0, 1);
        info.newton_iterations = info.newton_iterations + it;
    end
    if converged
        y = yTry;
        info.method = 'Newton';
    else
        % 2. continuation in the drive
        problem = local_set_floor(problem, y0);
        lambda = 0;
        step = local_setting(conditions, 'steady_state_lambda0');
        stepMin = local_setting(conditions, 'steady_state_lambda_min');
        easy = local_setting(conditions, 'steady_state_easy_iterations');
        yLambda = y0;
        while lambda < 1 && step >= stepMin
            lambdaNext = min(1, lambda + step);
            floorSaved = problem.floor_eV;
            [yTry, converged, it, problem] = local_solve_with_floor(problem, yLambda, lambdaNext);
            info.newton_iterations = info.newton_iterations + it;
            if converged
                lambda = lambdaNext;
                yLambda = yTry;
                info.lambda_steps = info.lambda_steps + 1;
                if it <= easy
                    step = 2*step;
                end
            else
                problem.floor_eV = floorSaved;
                info.failed_steps = info.failed_steps + 1;
                step = step/2;
            end
        end
        if lambda >= 1
            y = yLambda;
            info.method = 'continuation';
        else
            reasons{end+1} = sprintf('the continuation stalled at %.4g%% of the drive', 100*lambda);
        end
    end
end
if isempty(y)
    % 3. pseudo-transient
    fprintf('Steady state: pseudo-transient time integration (%s)\n', strjoin(reasons, ', '));
    noPolish = {'precipitates', 'surface growth', 'a free surface Fermi level'};
    newtonCheck = (~hasInterface || statesInResidual) && ~any(ismember(noPolish, reasons));
    if newtonCheck
        ends = local_pseudo_transient_ends(conditions);
    else
        ends = local_setting(conditions, 'steady_state_time_s');
    end
    info.method = 'pseudo-transient';
    pieceY = Y0;
    pieceDrives = drives;
    timeDone = 0;
    yEnd = [];
    for k = 1:numel(ends)
        sol = local_pseudo_transient(model, conditions, defects, mesh, bcL, bcR, pieceY, pieceDrives, ends(k) - timeDone, timeDone == 0);
        info.pseudo_transient_steps = info.pseudo_transient_steps + sol.nsteps;
        timeDone = ends(k);
        yEnd = sol.Yc{end};
        if newtonCheck
            % Newton from the end of this piece (same mesh: no growth)
            problem = local_set_floor(problem, yEnd);
            [yTry, converged, it, problem] = local_solve_with_floor(problem, yEnd, 1);
            info.newton_iterations = info.newton_iterations + it;
            if converged
                y = yTry;
                info.method = 'pseudo-transient + Newton';
                fprintf('Steady state: Newton converged after time integration to %g s\n', ends(k));
                break
            end
        end
        [pieceY, pieceVR, pieceZ] = local_unpack(yEnd, model, mesh, drives, c0);
        pieceDrives.vR0 = pieceVR;
        pieceDrives.Z0 = pieceZ;
    end
    if isempty(y)
        info.converged = false;
        [Y, vR, Z] = local_unpack(yEnd, model, mesh, drives, c0);
        fprintf('Steady state: end of the time integration to %g s (no Newton check)\n', timeDone);
        return
    end
end
info.converged = true;
info.relative_residual = local_relative_residual(problem, y);
[Y, vR, Z] = local_unpack(y, model, mesh, drives, c0);
details = '';
if info.lambda_steps > 0
    details = sprintf(', %d drive steps (%d halved)', info.lambda_steps, info.failed_steps);
end
if info.pseudo_transient_steps > 0
    details = sprintf('%s, %d time steps', details, info.pseudo_transient_steps);
end
fprintf('Steady state (%s): %d Newton iterations%s; V = %+.4f V; largest scaled residual %.1e\n', info.method, info.newton_iterations, details, vR*kT, info.relative_residual);
end


function [laws, possible] = local_interface_laws(drives, model, lawWeights)
% Conserved totals of the interface unknowns in the steady state: one per
% bin of states (the unknowns of its charge states) and one per total of
% sheet species that the interface reactions conserve (local_sheet_laws).
% lawWeights are the weights of the conservation laws of the bulk species
% (D3RP_conservation_laws.m).  laws is a cell of member index vectors (the
% law replaces the row of its largest member); possible is false when the
% steady residual cannot hold the interface (a capture carrier with no
% diffusion, whose node law the states would break, species blocked at a
% layer boundary, or interface reactions whose totals local_sheet_laws
% cannot hold).
laws = {};
possible = true;
if ~isfield(drives, 'interface') || isempty(drives.interface)
    return
end
interface = drives.interface;
mobile = model.D_depth(:) > 0;
if ~isempty(interface.m_species) && ~all(mobile(interface.m_species))
    possible = false;
    return
end
faces = interface.faces;
sheetFirst = interface.n_unknowns + 1;
sheet = {};
hasReactions = false;
if ~isempty(faces)
    if isfield(faces, 'blocked_species') && ~isempty(faces.blocked_species)
        possible = false;
        return
    end
    sheetFirst = faces.first_unknown + 1;
    if ~isempty(faces.r_entry)
        hasReactions = true;
        [sheet, possible] = local_sheet_laws(faces, lawWeights);
        if ~possible
            return
        end
    end
end
keys = zeros(0, 2);
for u = 1:(sheetFirst - 1)
    key = [interface.u_entry(u), interface.u_bin(u)];
    found = 0;
    for k = 1:size(keys, 1)
        if all(keys(k, :) == key)
            found = k;
        end
    end
    if found == 0
        keys(end+1, :) = key;
        laws{end+1} = u;
    else
        laws{found}(end+1) = u;
    end
end
if hasReactions
    for k = 1:numel(sheet)
        laws{end+1} = sheetFirst - 1 + sheet{k};
    end
else
    for u = sheetFirst:interface.n_unknowns
        laws{end+1} = u;
    end
end
end


function [laws, possible] = local_sheet_laws(faces, lawWeights)
% Totals of sheet species that every interface reaction conserves (the left
% null space of their stoichiometry, in reduced row echelon form): e.g. the
% occupants of a site that the reactions only move between charge states.
% laws is a cell of member index vectors into the sheet species; possible is
% false when the steady residual cannot hold them: a reaction moves a bulk
% species that a conservation law of the bulk holds (that law would then
% span bulk and sheet), or a total has weights other than 1.
laws = {};
possible = true;
kind = faces.t_kind(:);
index = faces.t_index(:);
bulk = index(kind == 0);
if ~isempty(bulk) && ~isempty(lawWeights) && any(any(lawWeights(:, bulk) ~= 0))
    possible = false;
    return
end
nSheet = faces.n_sheet;
S = zeros(nSheet, numel(faces.r_entry));
for t = find(kind == 1)'
    S(index(t), faces.t_reaction(t)) = S(index(t), faces.t_reaction(t)) + faces.t_side(t)*faces.t_nu(t);
end
[R, pivots] = D3RP_row_echelon_form(S');
free = setdiff(1:nSheet, pivots);
if isempty(free)
    return
end
basis = zeros(numel(free), nSheet);
for k = 1:numel(free)
    basis(k, free(k)) = 1;
    for r = 1:numel(pivots)
        basis(k, pivots(r)) = -R(r, free(k));
    end
end
[L, lawPivots] = D3RP_row_echelon_form(basis);
for k = 1:numel(lawPivots)
    members = find(L(k, :) ~= 0);
    if any(abs(L(k, members) - 1) > 1e-12)
        laws = {};
        possible = false;
        return
    end
    laws{end+1} = members;
end
end


function value = local_setting(conditions, name)
defaults = struct('steady_state_newton_maxit', 60, 'steady_state_tol', 1e-10, 'steady_state_lambda0', 0.02, 'steady_state_lambda_min', 1e-6, 'steady_state_easy_iterations', 8, 'steady_state_ramp_s', 1, 'steady_state_time_s', 1e12, 'steady_state_floor_iterations', 20, 'steady_state_method', 'auto');
value = defaults.(name);
if isfield(conditions.solver, name)
    value = conditions.solver.(name);
end
end


function problem = local_problem(model, conditions, mesh, bcL, bcR, laws, totals, totalsGlobal, drives, stateLaws, stateTotals, statesInResidual)
% the steady residual's data: drive, conservation rows, tunneling settings
% and, when the interface states are unknowns of the steady residual, their
% laws (local_interface_laws)
problem = struct();
problem.interface = [];
problem.state_laws = {};
problem.state_totals = zeros(1, 0);
if statesInResidual
    problem.interface = drives.interface;
    problem.state_laws = stateLaws;
    problem.state_totals = stateTotals;
end
problem.model = model;
problem.conditions = conditions;
problem.mesh = mesh;
problem.bcL = bcL;
problem.bcR = bcR;
problem.laws = laws;
problem.totals = totals;
problem.global_totals = totalsGlobal;
problem.nv = model.Ns + 1;
problem.c0 = conditions.solver.c_shift;
kT = conditions.kB*conditions.T_anneal;
problem.kT = kT;
floating = ~mesh.symmetric;
problem.tunneling_feedback = floating && isfield(conditions, 'schottky_tunneling_feedback') && logical(conditions.schottky_tunneling_feedback);
% the barriers of the tunneling feedback and of the metal-trap exchange
% (D3RP_barrier_make.m), each with the Fermi level of its contact's metal
problem.barriers = {};
if problem.tunneling_feedback
    problem.barriers = D3RP_barrier_list(model, conditions);
end
problem.trap_setups = {};
if floating
    problem.trap_setups = D3RP_trap_tunneling_setups(model, conditions, mesh);
end
problem.field_enhancement = D3RP_field_enhancement_setup(model, conditions);
problem.band_to_band_tunneling = D3RP_band_to_band_tunneling_setup(model, conditions);
problem.barrier_EF_eV = zeros(1, numel(problem.barriers));
for k = 1:numel(problem.barriers)
    problem.barrier_EF_eV(k) = local_metal_fermi_level(problem.barriers{k}, bcL, bcR, kT);
end
problem.trap_EF_eV = zeros(1, numel(problem.trap_setups));
for k = 1:numel(problem.trap_setups)
    problem.trap_EF_eV(k) = local_metal_fermi_level(problem.trap_setups{k}.barrier, bcL, bcR, kT);
end
problem.floor_eV = [];
% the drive at lambda: V_start + lambda*(V_target - V_start), lambda*generation
problem.has_bias = ~isempty(drives.bias);
problem.V_start = drives.vR0*kT;
if problem.has_bias
    problem.V_target = D3RP_bias_voltage(conditions, 0);
    problem.R_over_kT = drives.bias.series_resistance/kT;
end
problem.has_light = ~isempty(drives.light);
if problem.has_light
    problem.generation = D3RP_light_cell_generation(conditions, mesh, 0);
    problem.generation_species = [model.ie, model.ih];
end
% index sets of the unknowns (node-major; vR last)
J = mesh.J;
nv = problem.nv;
isU = true(nv, J);
isU(1, :) = false;
isU = isU(:);
if ~isempty(problem.interface)
    isU = [isU; true(problem.interface.n_unknowns, 1)];
end
if floating
    isU = [isU; false];
end
problem.is_u = isU;
problem.is_phi = ~isU;
% rows replaced by the conservation laws (row = (j - 1)*nv + 1 + pivot)
rows = zeros(1, 0);
lawIndex = zeros(1, 0);
nodeIndex = zeros(1, 0);
for k = 1:numel(laws.pivot)
    for j = find(laws.active(k, :))
        rows(end+1) = (j - 1)*nv + 1 + laws.pivot(k);
        lawIndex(end+1) = k;
        nodeIndex(end+1) = j;
    end
end
problem.node_law_count = numel(rows);
for k = find(laws.is_global)
    rows(end+1) = (laws.node(k) - 1)*nv + 1 + laws.pivot(k);
end
problem.law_rows = rows;
problem.law_index = lawIndex;
problem.law_node = nodeIndex;
end


function problem = local_set_floor(problem, y)
if problem.tunneling_feedback
    % one floor per barrier (a right barrier's frame moves with vR, the last unknown)
    problem.floor_eV = zeros(1, numel(problem.barriers));
    for k = 1:numel(problem.barriers)
        vR = 0;
        if strcmp(problem.barriers{k}.side, 'right')
            vR = y(end);
        end
        problem.floor_eV(k) = local_tunneling_floor(y, problem.model, problem.conditions, problem.mesh, problem.barriers{k}, problem.barrier_EF_eV(k), vR);
    end
end
end


function ts = local_time_step(problem, lambda)
model = problem.model;
ts = struct('a0', 0, 'dt', 1, 'H', zeros(model.Ns, problem.mesh.J), 'HD', 0);
if ~isempty(problem.trap_setups)
    ts.trap_tunneling = cell(1, numel(problem.trap_setups));
    for k = 1:numel(problem.trap_setups)
        entry = struct();
        entry.setup = problem.trap_setups{k};
        entry.metal_EF_eV = problem.trap_EF_eV(k);
        ts.trap_tunneling{k} = entry;
    end
end
if ~isempty(problem.field_enhancement)
    ts.field_enhancement = problem.field_enhancement;
end
if ~isempty(problem.band_to_band_tunneling)
    ts.band_to_band_tunneling = problem.band_to_band_tunneling;
end
if problem.tunneling_feedback
    ts.tunneling = cell(1, numel(problem.barriers));
    for k = 1:numel(problem.barriers)
        entry = struct();
        entry.barrier = problem.barriers{k};
        entry.metal_EF_eV = problem.barrier_EF_eV(k);
        entry.floor_eV = problem.floor_eV(k);
        ts.tunneling{k} = entry;
    end
end
if problem.has_bias
    V = problem.V_start + lambda*(problem.V_target - problem.V_start);
    ts.bias = struct('V_over_kT', V/problem.kT, 'R_over_kT', problem.R_over_kT);
end
if problem.has_light
    ts.generation = lambda*problem.generation;
    ts.generation_species = problem.generation_species;
end
if ~isempty(problem.interface)
    ts.interface = problem.interface;
    ts.H_interface = zeros(problem.interface.n_unknowns, 1);
    ts.steady_scale_time_s = local_setting(problem.conditions, 'steady_state_time_s');
end
end


function [F, Jm] = local_residual(problem, y, lambda, needJac)
% steady residual with the conservation rows
mesh = problem.mesh;
ts = local_time_step(problem, lambda);
if needJac
    [F, Jm] = D3RP_assemble(y, problem.model, problem.conditions, mesh, problem.bcL, problem.bcR, ts, true);
else
    F = D3RP_assemble(y, problem.model, problem.conditions, mesh, problem.bcL, problem.bcR, ts, false);
    Jm = [];
end
if isempty(problem.law_rows) && isempty(problem.state_laws)
    return
end
nv = problem.nv;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
expW = exp(Y(2:end, :));
c = max(expW - problem.c0, 0);
weights = problem.laws.weights;
atol = problem.conditions.solver.atol_conc;
entryRows = zeros(0, 1);
entryCols = zeros(0, 1);
entryValues = zeros(0, 1);
for m = 1:problem.node_law_count
    row = problem.law_rows(m);
    k = problem.law_index(m);
    j = problem.law_node(m);
    total = problem.totals(k, j);
    scale = max(abs(total), atol);
    F(row) = (weights(k, :)*c(:, j) - total)/scale;
    if needJac
        species = find(weights(k, :));
        entryRows = [entryRows; repmat(row, numel(species), 1)];
        entryCols = [entryCols; (j - 1)*nv + 1 + species(:)];
        entryValues = [entryValues; weights(k, species)'.*expW(species, j)/scale];
    end
end
volume = mesh.V(:)';
for k = find(problem.laws.is_global)
    row = (problem.laws.node(k) - 1)*nv + 1 + problem.laws.pivot(k);
    total = problem.global_totals(k);
    scale = max(abs(total), atol*sum(volume));
    F(row) = (sum(volume.*(weights(k, :)*c)) - total)/scale;
    if needJac
        for i = find(weights(k, :))
            entryRows = [entryRows; repmat(row, J, 1)];
            entryCols = [entryCols; ((1:J)' - 1)*nv + 1 + i];
            entryValues = [entryValues; (volume.*weights(k, i).*expW(i, :)/scale)'];
        end
    end
end
% interface states: the total of each bin, a sheet species no reaction touches held
stateRows = zeros(1, 0);
if ~isempty(problem.state_laws)
    first = nv*J;
    expZ = exp(y(first + (1:problem.interface.n_unknowns)));
    n = max(expZ - problem.c0, 0);
    stateRows = zeros(1, numel(problem.state_laws));
    for k = 1:numel(problem.state_laws)
        members = problem.state_laws{k};
        % the law replaces the row of its largest member: a member far below
        % the resolution c_shift leaves its row's balance to the law, so the
        % rows kept are those of members that are resolved
        [~, largest] = max(n(members));
        row = first + members(largest);
        stateRows(k) = row;
        total = problem.state_totals(k);
        scale = 1;
        if total ~= 0
            scale = abs(total);
        end
        F(row) = (sum(n(members)) - total)/scale;
        if needJac
            entryRows = [entryRows; repmat(row, numel(members), 1)];
            entryCols = [entryCols; first + members(:)];
            entryValues = [entryValues; expZ(members)/scale];
        end
    end
end
if needJac
    N = size(Jm, 1);
    keep = ones(N, 1);
    keep(problem.law_rows) = 0;
    keep(stateRows) = 0;
    Jm = spdiags(keep, 0, N, N)*Jm + sparse(entryRows, entryCols, entryValues, N, N);
end
end


function [y, converged, it] = local_newton(problem, yStart, lambda)
% damped Newton on the steady residual
sv = problem.conditions.solver;
isU = problem.is_u;
isPhi = problem.is_phi;
wmin = log(problem.c0);
tol = local_setting(problem.conditions, 'steady_state_tol');
maxit = local_setting(problem.conditions, 'steady_state_newton_maxit');
y = yStart;
dPrevious = Inf;
converged = false;
for it = 1:maxit
    [F, Jm] = local_residual(problem, y, lambda, true);
    if ~all(isfinite(F))
        return
    end
    rowScale = 1./full(max(abs(Jm), [], 2));
    N = numel(rowScale);
    [LL, UU, PP] = lu(spdiags(rowScale, 0, N, N)*Jm);
    lastwarn('');
    dy = -(UU\(LL\(PP*(rowScale.*F))));
    if ~all(isfinite(dy))
        return
    end
    dp = max(abs(dy(isPhi)));
    cBefore = max(exp(y(isU)) - problem.c0, 0);
    weightBefore = cBefore./(cBefore + sv.atol_conc);
    dyU = dy(isU);
    clipped = any(abs(dyU) > sv.du_limit & weightBefore > 1e-6) || dp > sv.dphi_limit;
    dy(isU) = max(min(dyU, sv.du_limit), -sv.du_limit);
    dy(isPhi) = max(min(dy(isPhi), sv.dphi_limit), -sv.dphi_limit);
    yOld = y;
    y = y + dy;
    y(isU) = max(min(y(isU), sv.u_max), wmin);
    cAfter = max(exp(y(isU)) - problem.c0, 0);
    weight = max(cAfter./(cAfter + sv.atol_conc), weightBefore);
    errorU = max(abs(y(isU) - yOld(isU)).*weight);
    dp = max(abs(y(isPhi) - yOld(isPhi)));
    dNow = max(errorU, dp);
    if ~clipped && dNow < tol
        converged = true;
        return
    end
    % round-off floor: tiny updates that stop decreasing
    if ~clipped && dNow < 1e3*tol && dNow > 0.5*dPrevious
        converged = true;
        return
    end
    dPrevious = dNow;
end
end


function [y, converged, iterations, problem] = local_solve_with_floor(problem, y, lambda)
% Newton at lambda, with the tunneling floor updated from the converged state until it holds
iterations = 0;
rounds = max(local_setting(problem.conditions, 'steady_state_floor_iterations'), 1);
converged = false;
for round = 1:rounds
    floorBefore = problem.floor_eV;
    [yNew, converged, it] = local_newton(problem, y, lambda);
    iterations = iterations + it;
    if ~converged
        return
    end
    y = yNew;
    if ~problem.tunneling_feedback
        return
    end
    problem = local_set_floor(problem, y);
    if ~isempty(floorBefore) && max([abs(problem.floor_eV - floorBefore), 0]) < 1e-12
        return
    end
end
end


function residual = local_relative_residual(problem, y)
% largest steady residual relative to the gross terms of its row, each
% species row weighted by c/(c + atol_conc) as in the Newton test
F = local_residual(problem, y, 1, false);
weight = ones(numel(F), 1);
c = max(exp(y(problem.is_u)) - problem.c0, 0);
weight(problem.is_u) = c./(c + problem.conditions.solver.atol_conc);
residual = max(abs(F).*weight);
end


function ends = local_pseudo_transient_ends(conditions)
% end times of the pieces of the time integration: 100 ramps, then a factor
% 100 each, to steady_state_time_s
rampTime = local_setting(conditions, 'steady_state_ramp_s');
longTime = local_setting(conditions, 'steady_state_time_s');
ends = [];
t = 100*rampTime;
while t < longTime
    ends(end + 1) = t;
    t = 100*t;
end
ends(end + 1) = longTime;
end


function sol = local_pseudo_transient(model, conditions, defects, mesh, bcL, bcR, Y0, drives, duration, ramp)
% time integration for duration (s) with the light as at t = 0 and the bias
% at that of t = 0, ramped linearly from the start's voltage over
% steady_state_ramp_s when ramp is true (a bias table on a copy of the
% conditions)
runConditions = conditions;
rampTime = local_setting(conditions, 'steady_state_ramp_s');
runConditions.t_out = duration;
runDrives = drives;
if ~isempty(drives.bias)
    Vtarget = D3RP_bias_voltage(conditions, 0);
    fields = {'bias_function', 'bias_breakpoints_s'};
    for k = 1:numel(fields)
        if isfield(runConditions, fields{k})
            runConditions = rmfield(runConditions, fields{k});
        end
    end
    if ramp
        runConditions.bias_times_s = [0, rampTime];
        runConditions.bias_voltages_V = [drives.vR0*conditions.kB*conditions.T_anneal, Vtarget];
        runConditions.t_out = [rampTime, duration];
    else
        runConditions.bias_times_s = 0;
        runConditions.bias_voltages_V = Vtarget;
    end
    runDrives.bias = D3RP_bias_settings(runConditions);
end
if ~isempty(drives.light)
    factor = D3RP_light_factor(conditions, 0);
    fields = {'light_times_s', 'light_factors'};
    for k = 1:numel(fields)
        if isfield(runConditions, fields{k})
            runConditions = rmfield(runConditions, fields{k});
        end
    end
    if ~isfield(runConditions, 'generation_function')
        runConditions.light_photon_flux_cm2_s = conditions.light_photon_flux_cm2_s*factor;
    end
    runDrives.light = D3RP_light_settings(runConditions);
end
sol = D3RP_transient(model, runConditions, defects, mesh, bcL, bcR, Y0, runDrives);
end


function [Y, vR, Z] = local_unpack(y, model, mesh, drives, c0)
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
Y(2:end, :) = log(max(exp(Y(2:end, :)) - c0, 0) + realmin);
Z = [];
if isfield(drives, 'interface') && ~isempty(drives.interface)
    Z = y(nv*J + (1:drives.interface.n_unknowns));
end
vR = 0;
if ~mesh.symmetric
    vR = y(end);
end
end


function floorEnergy = local_tunneling_floor(y, model, conditions, mesh, barrier, metalEF, vR)
% energy floor of the tunneling source of one barrier (D3RP_barrier_make.m)
% from the state y (as D3RP_transient.m); vR: the right contact's offset in
% y (right barriers)
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
phi = Y(1, :);
c = max(exp(Y(2:end, :)) - conditions.solver.c_shift, 0);
lnc = log(max(c, 1e-300));
icar = model.icar;
deltaCarriers = carrier_degeneracy(lnc(icar, :) - D3RP_node_lnN(model, icar), model.car_is_band, model.car_degen, conditions);
kT = conditions.kB*conditions.T_anneal;
% the degeneracy term of every species (zero but for the carriers)
del = zeros(size(lnc));
del(icar, :) = deltaCarriers;
[band, quasiFermi] = D3RP_barrier_frame_energies(barrier, model, phi, metalEF, kT, vR, lnc, del);
source = D3RP_schottky_tunneling_source(D3RP_barrier_frame_positions_nm(barrier, mesh.x), band, quasiFermi, conditions.T_anneal, conditions, [], false, barrier.constants);
floorEnergy = source.floor_eV;
end


function metalEF = local_metal_fermi_level(barrier, bcL, bcR, kT)
% Fermi level of the metal of a barrier's contact (eV, the bands' scale; the
% right contact's moves with the device voltage vR, added by the frame)
if strcmp(barrier.side, 'left')
    metalEF = D3RP_barrier_contact_metal_fermi_level(barrier, bcL, kT);
else
    metalEF = D3RP_barrier_contact_metal_fermi_level(barrier, bcR, kT);
end
end
