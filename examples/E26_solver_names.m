%% E26_solver_names.m
% The eight KROGER solver names (core/solver_names.m): 0D or 1D, solved for
% equilibrium (EQ), steady state (SS), a transient under constant drive (TR)
% or a time-dependent drive (TD).
%   (a) solver_choice picks the name and engine from the fields of the
%       conditions
%   (b) solver_problems: an unknown name, a solver not built yet, SS for a
%       changing bias, TD with steady_state set, a 0D name for a wafer and TR
%       for a changing bias
%   (c) KROGER.solve('auto', ...) gives exactly the result of the engine
%       called directly (KROGER.D3RP1D_TD on the AB wafer of E22)
%   (d) the solver name of a problem file: 1D.TR warns for the stage that
%       ramps the bias
% pyKROGER: tests/test_solvers.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
fprintf('(a) the solver chosen from the conditions\n');
device = struct('T_anneal', 300, 't_out', [1e-9 1e-8], 'bias_series_resistance_ohm', 0, 'bias_times_s', [0 1e-9], 'bias_voltages_V', [0 -2]);
held = device;
held.bias_voltages_V = [-2 -2];
sine = struct('T_anneal', 300, 't_out', 1, 'bias_function', 'sine', 'bias_series_resistance_ohm', 0);
generation = struct('name', 'pairs', 'time', [0 100], 'rate', [1 1]);
madeHeld = struct('T_anneal', 300, 't_out', 1, 'defect_generation', struct('species', {{'A', 'B'}}, 'rate_cm3_s', 1e12, 'times_s', [0 10], 'factors', [1 1]));
madeOff = madeHeld;
madeOff.defect_generation.factors = [1 0];
cases = {
    struct('T_equilibrium', 1000), '0D.EQ', 'EQ'
    struct('qfl_T', 300, 'T_anneal', 300, 't_out', 1), '0D.SS', 'qfl_steady_state'
    struct('DK_time', [0 1e4], 'DK_T', 300), '0D.TR', 'DK'
    struct('DK_time', [0 1e4], 'DK_T', [600 300]), '0D.TD', 'DK'
    struct('DK_time', [0 1e4], 'DK_T', 300, 'DK_generation', generation), '0D.TD', 'DK'
    struct('SQ_time', [0 100], 'SQ_T', [1000 300]), '0D.TD', 'SQ'
    struct('T_anneal', 1273, 't_out', [1 10]), '1D.TR', 'D3RP1D'
    held, '1D.TR', 'D3RP1D_TD'
    device, '1D.TD', 'D3RP1D_TD'
    sine, '1D.TD', 'D3RP1D_TD'
    madeHeld, '1D.TR', 'D3RP1D'
    madeOff, '1D.TD', 'D3RP1D'
    };
wrong = 0;
for k = 1:size(cases, 1)
    choice = solver_choice(cases{k, 1});
    fprintf('  %-6s %-17s %s\n', choice.name, choice.engine, choice.reason);
    isRight = strcmp(choice.name, cases{k, 2}) && strcmp(choice.engine, cases{k, 3}) && isempty(solver_problems(choice.name, cases{k, 1}));
    wrong = wrong + ~isRight;
end
report_check('cases with a wrong choice', wrong, 0);

fprintf('\n(b) names that do not fit\n');
steadyHeld = held;
steadyHeld.steady_state = true;
checks = {'1D.XX', device, 'error', 'is not one of'
    '1D.EQ', device, 'error', 'not built yet'
    '1D.SS', device, 'warning', 'bias_voltages_V changes'
    '1D.TD', steadyHeld, 'error', 'which is ''1D.SS'''
    '0D.TD', device, 'error', 'which is ''1D.TD'''
    '1D.TR', device, 'warning', 'bias_voltages_V changes'
    '0D.SS', struct('T_equilibrium', 1000), 'error', 'which is ''0D.EQ'''};
wrong = 0;
for k = 1:size(checks, 1)
    problems = solver_problems(checks{k, 1}, checks{k, 2});
    fprintf('  %s: %s\n', problems(1).level, problems(1).message);
    wrong = wrong + ~(strcmp(problems(1).level, checks{k, 3}) && ~isempty(strfind(problems(1).message, checks{k, 4})));
end
wrong = wrong + ~isempty(solver_problems('1D.TD', held));
wrong = wrong + ~isempty(solver_problems('1D.SS', held));
report_check('messages of the wrong kind', wrong, 0);

fprintf('\n(c) a run by name equals the engine\n');
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.bias_times_s = [0, 1e-9];
conditions.bias_voltages_V = [0, -0.5];
conditions.t_out = [1e-9, 1e-8];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
options.accept_warnings = true;
direct = KROGER.D3RP1D_TD(conditions, defects, rxns, [], [], options);
byName = KROGER.solve('auto', conditions, defects, rxns, options);
differences = ~isequal(direct.currents.J_total, byName.currents.J_total);
for k = 1:numel(direct.prof)
    differences = differences + ~isequal(direct.prof(k).C, byName.prof(k).C);
end
report_check('outputs that differ from KROGER.D3RP1D_TD', differences, 0);

fprintf('\n(d) the solver name of a problem file (Ag_TID_sim v7)\n');
[problem, folder] = D3RP_problem_load(fullfile('..', 'problems', 'Ag_TID_sim', 'Ag_TID_sim_v7_problem.json'));
names = {'D3RP1D_TD', '1D.TD', '1D.TR'};
expected = [0 0 1];
counts = zeros(1, numel(names));
for n = 1:numel(names)
    problem.solver = names{n};
    [stageConditions, stageDefects, stageRxns] = D3RP_problem_conditions(problem, folder);
    report = D3RP_problem_check_stages(problem, stageConditions, stageDefects, stageRxns);
    hits = report.warnings(~cellfun(@isempty, strfind(report.warnings, 'solver')));
    counts(n) = numel(hits);
    fprintf('  %-9s %d solver warnings\n', names{n}, counts(n));
end
report_check('solver warnings other than for the 1D.TR bias ramp', sum(abs(counts - expected)), 0);
