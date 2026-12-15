function report = D3RP_problem_check_stages(problem, conditions, defects, rxns, report)
% Checks of every stage of a D3RP problem (D3RP_problem_run.m): the
% conditions of each stage as a KROGER.D3RP1D_TD run (D3RP_problem_check.m),
% its concentrations added at the start (add_at_start) and a bias table that
% ends in a ramp before the last output time.  A message found in several
% stages is listed once, with its stages ("every stage: ..." when all).
% conditions: the problem's conditions (D3RP_problem_conditions.m).  Adds to
% report if given.
% pyKROGER: pykroger.d3rp.problem_check.check_stages (same messages).
if nargin < 5 || isempty(report)
    report = D3RP_problem_check_new_report();
end
stages = problem.stages;
if isstruct(stages)
    stages = num2cell(stages);
end
numStages = numel(stages);
thickness = D3RP_problem_check_thickness_um(conditions);
kinds = {'errors', 'warnings', 'notes'};
foundMessages = struct('errors', {{}}, 'warnings', {{}}, 'notes', {{}});
foundLabels = struct('errors', {{}}, 'warnings', {{}}, 'notes', {{}});
for k = 1:numStages
    stage = stages{k};
    label = sprintf('stage %d', k);
    if isfield(stage, 'name') && ~isempty(stage.name)
        label = sprintf('stage %d (%s)', k, stage.name);
    end
    stageReport = D3RP_problem_check_new_report();
    runConditions = [];
    try
        runConditions = D3RP_problem_stage_conditions(conditions, stage);
    catch problemError
        message = regexprep(problemError.message, '^D3RP_problem_stage_conditions: ', '');
        stageReport.errors{end+1} = message;
    end
    hasConditions = ~isempty(runConditions);
    if hasConditions
        stageReport = D3RP_problem_check(runConditions, defects, rxns, 'D3RP1D_TD', [], stageReport);
    end
    hasAdditions = isfield(stage, 'add_at_start') && ~isempty(stage.add_at_start);
    if hasAdditions
        stageReport = local_check_additions(stage.add_at_start, conditions, defects, thickness, k, stageReport);
    end
    if hasConditions
        stageReport = local_check_stage_bias(runConditions, stageReport);
        stageReport = local_check_stage_solver(problem, runConditions, stageReport);
    end
    for c = 1:numel(kinds)
        kind = kinds{c};
        for m = 1:numel(stageReport.(kind))
            message = stageReport.(kind){m};
            index = find(strcmp(foundMessages.(kind), message), 1);
            if isempty(index)
                foundMessages.(kind){end+1} = message;
                foundLabels.(kind){end+1} = {label};
            else
                foundLabels.(kind){index}{end+1} = label;
            end
        end
    end
end
for c = 1:numel(kinds)
    kind = kinds{c};
    for m = 1:numel(foundMessages.(kind))
        message = foundMessages.(kind){m};
        labels = foundLabels.(kind){m};
        if strcmp(kind, 'notes')
            text = message;
        elseif numel(labels) == numStages && numStages > 1
            text = sprintf('every stage: %s', message);
        else
            text = sprintf('%s: %s', strjoin(labels, ', '), message);
        end
        report.(kind){end+1} = text;
    end
end
end


function report = local_check_stage_solver(problem, conditions, report)
% with a solver name ('1D.TR' or '1D.TD', solver_names.m), whether the
% stage's drive is constant or changes as the name says
if ~isfield(problem, 'solver') || ~any(strcmp(problem.solver, {'1D.TR', '1D.TD'}))
    return
end
solver = problem.solver;
if isfield(conditions, 'steady_state') && logical(conditions.steady_state)
    solver = '1D.SS';
end
problems = solver_problems(solver, conditions);
for k = 1:numel(problems)
    kind = [problems(k).level, 's'];
    report.(kind){end+1} = problems(k).message;
end
end


function report = local_check_stage_bias(conditions, report)
% warning for a stage whose output times outrun a bias table that ends in a
% ramp (the ramp would stop early and the voltage be held at its last value)
if isfield(conditions, 'bias_function')
    return
end
times = D3RP_problem_check_values(conditions, 'bias_times_s');
voltages = D3RP_problem_check_values(conditions, 'bias_voltages_V');
outputs = D3RP_problem_check_values(conditions, 't_out');
isUsable = numel(times) >= 2 && numel(voltages) == numel(times) && ~isempty(outputs);
if ~isUsable
    return
end
endsInRamp = times(end) > times(end-1) && voltages(end) ~= voltages(end-1);
if endsInRamp && max(outputs) > max(times)
    report.warnings{end+1} = sprintf('the output times run to %g s but the bias table ends in a ramp at %g s (the voltage is then held at %g V): extend bias_times_s or shorten the output times', max(outputs), max(times), voltages(end));
end
end


function report = local_check_additions(additions, conditions, defects, thickness, k, report)
limits = D3RP_problem_check_limits();
species = {};
if isfield(additions, 'species')
    species = additions.species;
end
if ischar(species)
    species = {species};
end
amounts = D3RP_problem_check_values(additions, 'concentrations_cm3');
if k == 1
    report.errors{end+1} = 'the first stage cannot add concentrations (add_at_start; it starts from the initial state)';
end
if numel(amounts) ~= numel(species)
    report.errors{end+1} = 'add_at_start needs one concentration per species';
end
if any(amounts < 0)
    report.errors{end+1} = 'add_at_start.concentrations_cm3 must be zero or positive';
end
if isstruct(defects)
    known = [reshape(defects.cs_names, 1, []), D3RP_problem_check_carrier_names(conditions)];
    for s = 1:numel(species)
        if ~any(strcmp(known, species{s}))
            report.errors{end+1} = sprintf('add_at_start species %s is not a species of the defect database or a carrier', species{s});
        end
    end
end
xFrom = NaN;
xTo = NaN;
if isfield(additions, 'x_from_um')
    xFrom = additions.x_from_um;
end
if isfield(additions, 'x_to_um')
    xTo = additions.x_to_um;
end
isInside = xFrom <= xTo;
if isfinite(thickness)
    isInside = 0 <= xFrom && xFrom <= xTo && xTo <= thickness*(1 + 1e-9);
end
if ~isInside
    report.errors{end+1} = sprintf('add_at_start x_from_um .. x_to_um (%g .. %g um) is not inside the device (0 .. %g um) or is reversed', xFrom, xTo, thickness);
end
sites = D3RP_problem_check_values(conditions, 'num_sites');
sites = sites(isfinite(sites) & sites > 0);
if ~isempty(sites) && any(amounts > limits.site_density_fraction*min(sites))
    report.warnings{end+1} = sprintf('add_at_start adds a concentration within 10 %% of a site density (%.3g cm^-3)', min(sites));
end
end
