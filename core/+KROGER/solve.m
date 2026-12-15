function result = solve(name, conditions, defects, rxns, options)
% KROGER.solve - runs a KROGER problem by its solver name (solver_names.m:
% '0D.EQ' ... '1D.TD'), or by the name solver_choice.m picks when name is
% empty or 'auto'.  The problems of solver_problems.m act as those of the
% D3RP problem checker (D3RP_problem_check_decide.m): errors stop the run,
% warnings ask whether to go on unless options.accept_warnings.  Returns the
% engine's result unchanged.
%   KROGER.solve('auto', conditions, defects, rxns)
%   KROGER.solve('1D.TD', conditions, defects, rxns, options)
% options (optional struct): start (D3RP1D_TD), precips (DK, SQ, D3RP1D,
% D3RP1D_TD), dbt_params (DK), accept_warnings and ask (as in run_options of
% KROGER.D3RP1D_TD).
% pyKROGER: pykroger.solve
if nargin < 4
    rxns = [];
end
if nargin < 5 || isempty(options)
    options = struct();
end
start = local_option(options, 'start');
precips = local_option(options, 'precips');
dbtParams = local_option(options, 'dbt_params');
runOptions = struct();
fields = {'accept_warnings', 'ask'};
for k = 1:numel(fields)
    if isfield(options, fields{k})
        runOptions.(fields{k}) = options.(fields{k});
    end
end
choice = solver_choice(conditions);
if isempty(name) || strcmp(name, 'auto')
    name = choice.name;
    fprintf('Solver: %s (%s)\n', name, choice.reason);
end
report = struct('errors', {{}}, 'warnings', {{}}, 'notes', {{}});
problems = solver_problems(name, conditions);
for k = 1:numel(problems)
    kind = [problems(k).level, 's'];
    report.(kind){end+1} = problems(k).message;
end
D3RP_problem_check_decide(report, 'solve', runOptions);
engine = choice.engine;
if strcmp(name, '1D.SS')
    conditions.steady_state = true;
    engine = 'D3RP1D_TD';
end
switch engine
    case 'EQ'
        result = KROGER.EQ(conditions, defects);
    case 'qfl_steady_state'
        result = D3RP_qfl_steady_state(conditions, defects, rxns);
    case 'SQ'
        result = KROGER.SQ(conditions, defects, rxns, precips);
    case 'DK'
        result = KROGER.DK(conditions, defects, rxns, precips, dbtParams);
    case 'D3RP1D'
        result = KROGER.D3RP1D(conditions, defects, rxns, precips, runOptions);
    otherwise
        result = KROGER.D3RP1D_TD(conditions, defects, rxns, start, precips, runOptions);
end
end


function value = local_option(options, field)
value = [];
if isfield(options, field)
    value = options.(field);
end
end
