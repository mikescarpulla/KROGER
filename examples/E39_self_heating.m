%% E39_self_heating.m
% Self-heating of the wafer in a stage of a D3RP problem
% (self_heating_flag 'On', self_heating_thermal_resistance_K_W,
% self_heating_heat_capacity_J_K, self_heating_power_W,
% self_heating_power_times_s, self_heating_dT_max_K;
% D3RP/D3RP_self_heating_*.m; off by default).  One uniform wafer
% temperature from the heat balance with the heat sink,
%     C dT/dt = A J V + P_other - (T - T_sink)/R_th,
% updated between short pieces of the run, each a KROGER.D3RP1D_TD run at
% one temperature.  The AB wafer with a 1 eV Schottky barrier:
%   (a) off by default, and the checks
%   (b) the heat balance of one piece against the exact formula
%   (c) zero bias with 0.01 W of other power for 10 R C, then none for 10
%       R C: the wafer follows the heat balance exactly, and the second
%       stage starts where the first ended
%   (d) -0.5 V (forward) with R_th 100 K/W: the current grows as the wafer
%       warms and the wafer settles at T_sink + R_th A J V; the end values
%       for pyKROGER
% pyKROGER: tests/test_d3rp_self_heating.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = 1.0;
conditions.schottky_tunneling_mass = 0.3;
conditions.schottky_ifl_eps_r = 10;
conditions.schottky_richardson_A_cm2K2 = 41;
conditions.mesh_h0_nm = 0.2;
% the same solver settings as the pyKROGER tests of the AB wafer
conditions.solver.rtol = 0.02;
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
T0 = conditions.T_anneal;

fprintf('\n(a) off by default, and the checks\n');
plain = struct('name', 'heat', 'output_times_s', [1e-7, 1e-6], 'bias_times_s', [0, 1e-9, 1e-6], 'bias_voltages_V', [0, 0, 0]);
plain.bias_series_resistance_ohm = 0;
report_check('a stage without the fields has no self-heating', double(D3RP_self_heating_on(plain)), 0);
report_check('and no errors', numel(D3RP_self_heating_problems(plain)), 0);
heated = plain;
heated.self_heating_flag = 'On';
heated.self_heating_thermal_resistance_K_W = 1000;
heated.self_heating_heat_capacity_J_K = 1e-10;
report_check('a stage with the fields has self-heating', double(~D3RP_self_heating_on(heated)), 0);
report_check('and no errors', numel(D3RP_self_heating_problems(heated)), 0);
bad = heated;
bad = rmfield(bad, 'self_heating_thermal_resistance_K_W');
bad.self_heating_dT_max_K = 0;
bad.steady_state = true;
problems = D3RP_self_heating_problems(bad);
report_check('missing R_th, a bad dT_max and a steady state: three errors', abs(numel(problems) - 3), 0);
single = conditions;
single.self_heating_flag = 'On';
evalc('report = D3RP_problem_check(single, defects, rxns, ''D3RP1D_TD'');');
isRefused = any(~cellfun(@isempty, strfind(report.errors, 'stage of a problem')));
report_check('a single run refuses the fields', double(~isRefused), 0);

fprintf('\n(b) the heat balance of one piece\n');
step = heated;
step.self_heating_power_W = [0, 0.02, 0.02, 0];
step.self_heating_power_times_s = [0, 0, 5e-7, 5e-7];
heat = D3RP_self_heating_setup(step, 0, 300);
[T_end, other, sink] = D3RP_self_heating_advance(heat, 3e-8, 0.005);
report_check('T after 0.3 R C (K)', abs(T_end - (300 + 25*(1 - exp(-0.3)))), 1e-10);
report_check('the mean other power (W)', abs(other - 0.02), 1e-15);
report_check('the pieces are cut at the power step (s)', double(~any(heat.cuts == 5e-7)), 0);
report_check('the first piece runs to the bias time (s)', abs(D3RP_self_heating_next_length(heat) - 1e-9), 1e-21);

fprintf('\n(c) other power at zero bias, then none\n');
folder = tempname();
mkdir(folder);
save(fullfile(folder, 'ab_defects.mat'), 'defects');
save(fullfile(folder, 'ab_rxns.mat'), 'rxns');
base = conditions;
sections = D3RP_problem_sections();
stageFields = [{'t_out'}, setdiff(sections.stage, sections.material, 'stable')];
for m = 1:numel(stageFields)
    if isfield(base, stageFields{m})
        base = rmfield(base, stageFields{m});
    end
end
beam = heated;
beam.name = 'beam';
beam.self_heating_power_W = 0.01;
after = heated;
after.name = 'after';
problem = D3RP_problem_from_conditions(base, plain, 'ab_defects.mat', 'ab_rxns.mat', 'AB self-heating');
problem.stages = {beam, after};
options.accept_warnings = true;
evalc('[results, runConditions] = D3RP_problem_run(problem, folder, '''', options);');
history = D3RP_self_heating_history(results);
rise = 10*(1 - exp(-10));
isBeam = ~cellfun(@isempty, strfind(cellfun(@(r) r.stage_name, results, 'UniformOutput', false), 'beam'));
beamResults = results(isBeam);
report_check('the beam stage ends at T0 + 10 (1 - e^-10) K (relative)', abs((beamResults{end}.self_heating.T_end_K - T0)/rise - 1), 1e-9);
report_check('the second stage cools from there to the formula (relative)', abs((history.T_K(end) - T0)/(rise*exp(-10)) - 1), 1e-6);
report_check('no electrical power at zero bias (W)', max(abs(history.electrical_power_W)), 0);
report_check('no piece changes T by more than 1.5 dT_max (K)', double(max(abs(diff(history.T_K))) > 1.5), 0);
report_check('each piece runs at its own temperature (K)', max(abs(cellfun(@(c) c.T_anneal, runConditions) - history.T_run_K)), 1e-12);
report_check('the history runs to 2 us (s)', abs(history.t_s(end) - 2e-6), 1e-18);
fprintf('  %d pieces, wafer %.10f K above the sink at the end\n', numel(results), history.T_K(end) - T0);

fprintf('\n(d) forward bias heats the wafer\n');
forward = heated;
forward.name = 'forward';
forward.output_times_s = [1e-3, 1e-2];
forward.bias_times_s = [0, 1e-9, 1e-2];
forward.bias_voltages_V = [0, -0.5, -0.5];
forward.self_heating_thermal_resistance_K_W = 100;
forward.self_heating_heat_capacity_J_K = 1e-6;
problem.stages = {forward};
evalc('[results, runConditions] = D3RP_problem_run(problem, folder, '''', options);');
history = D3RP_self_heating_history(results);
P_end = -results{end}.currents.J_total(end)*0.5;
report_check('the wafer settles at T_sink + R_th A J V (relative)', abs((history.T_K(end) - T0)/(100*P_end) - 1), 1e-3);
report_check('more than 0.5 K above the sink', double(history.T_K(end) - T0 < 0.5), 0);
report_check('warmer, more power', double(history.electrical_power_W(end) < 1.03*history.electrical_power_W(5)), 0);
report_check('no piece changes T by more than 1.5 dT_max (K)', double(max(abs(diff(history.T_K))) > 1.5), 0);
fprintf('  %d pieces, wafer %.12e K above the sink, end J_total %.12e A/cm2\n', numel(results), history.T_K(end) - T0, results{end}.currents.J_total(end));
rmdir(folder, 's');
