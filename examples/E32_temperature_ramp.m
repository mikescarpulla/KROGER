%% E32_temperature_ramp.m
% Temperature that changes during a stage of a D3RP problem
% (T_anneal_times_s, T_anneal, T_anneal_dT_max_K, the names the 0D kinetics
% read too; the old temperature_times_s, temperature_K and
% temperature_dT_max_K still work, with a note;
% D3RP/D3RP_temperature_ramp_*.m; off by default).  D3RP_problem_run.m runs
% such a stage as consecutive pieces, each a KROGER.D3RP1D_TD run at one
% temperature (the mean of the table over the piece), with the drive tables
% cut to each piece and the ohmic faces at the bulk Fermi level of each
% piece's temperature.  The AB wafer with a 1 eV Schottky barrier at -2 V,
% heated by 10 K over 1 us in pieces of at most 5 K:
%   (a) the pieces and their temperatures
%   (b) the bias table cut to a piece gives the same voltage at every time
%   (c) the problem run equals the two runs chained by hand, the second
%       piece takes the bulk Fermi level of its temperature, the checks
%       pass, and the end values for pyKROGER
%       (tests/test_d3rp_temperature_ramp.py)
% pyKROGER: tests/test_d3rp_temperature_ramp.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = 1.0;
conditions.schottky_tunneling_mass = 0.3;
conditions.schottky_ifl_eps_r = 10;
conditions.schottky_richardson_A_cm2K2 = 41;
conditions.mesh_h0_nm = 0.2;
% the pyKROGER tests compare with the numbers of this run, made at rtol 0.02
% (the default before December 2026)
conditions.solver.rtol = 0.02;
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
T0 = conditions.T_anneal;
stage = struct();
stage.name = 'ramp';
stage.output_times_s = [1e-7, 1e-6];
stage.bias_times_s = [0, 1e-9, 1e-6];
stage.bias_voltages_V = [0, -2, -2];
stage.T_anneal_times_s = [0, 1e-6];
stage.T_anneal = [T0, T0 + 10];
stage.T_anneal_dT_max_K = 5;

fprintf('\n(a) the pieces\n');
pieces = D3RP_temperature_ramp_pieces(stage);
report_check('two pieces', abs(numel(pieces) - 2), 0);
report_check('at T0 + 2.5 K and T0 + 7.5 K (K)', max(abs([pieces.T_K] - (T0 + [2.5, 7.5]))), 1e-10);
report_check('the second starts at 0.5 us (s)', abs(pieces(2).t_from - 5e-7), 1e-20);

fprintf('\n(b) the bias table cut to a piece\n');
second = D3RP_temperature_ramp_window(stage, pieces(2), false, 'second');
largest = 0;
for t = linspace(0, 5e-7, 11)
    whole = D3RP_table_value(stage.bias_times_s, stage.bias_voltages_V, t + 5e-7);
    cut = D3RP_table_value(second.bias_times_s, second.bias_voltages_V, t);
    largest = max(largest, abs(whole - cut));
end
report_check('the same voltage at every time of the piece (V)', largest, 1e-12);
report_check('the outputs of the second piece: its end (s)', max(abs(second.output_times_s - 5e-7)), 1e-20);

fprintf('\n(c) the problem run against the runs chained by hand\n');
folder = tempname();
mkdir(folder);
save(fullfile(folder, 'ab_defects.mat'), 'defects');
save(fullfile(folder, 'ab_rxns.mat'), 'rxns');
base = conditions;
sections = D3RP_problem_sections();
for field = [{'t_out'}, setdiff(sections.stage, sections.material, 'stable')]
    if isfield(base, field{1})
        if ~isfield(stage, field{1}) && ~strcmp(field{1}, 't_out')
            stage.(field{1}) = base.(field{1});
        end
        base = rmfield(base, field{1});
    end
end
problem = D3RP_problem_from_conditions(base, stage, 'ab_defects.mat', 'ab_rxns.mat', 'AB temperature ramp');
options.accept_warnings = true;
[results, runConditions] = D3RP_problem_run(problem, folder, '', options);
report_check('one result per piece', abs(numel(results) - 2), 0);
report_check('the pieces run at their temperatures (K)', max(abs([runConditions{1}.T_anneal, runConditions{2}.T_anneal] - (T0 + [2.5, 7.5]))), 1e-10);
first = conditions;
first.T_anneal = T0 + 2.5;
first.bias_times_s = [0, 1e-9, 5e-7];
first.bias_voltages_V = [0, -2, -2];
first.t_out = [1e-7, 5e-7];
byHand = KROGER.D3RP1D_TD(first, defects, rxns, [], [], options);
later = conditions;
later.T_anneal = T0 + 7.5;
later.bias_times_s = [0, 5e-7];
later.bias_voltages_V = [-2, -2];
later.t_out = 5e-7;
laterOptions = options;
laterOptions.keep_start_reference = false;
byHand2 = KROGER.D3RP1D_TD(later, defects, rxns, byHand, [], laterOptions);
report_check('first piece equals the run by hand (cm^-3)', max(abs(results{1}.prof(end).C(:) - byHand.prof(end).C(:))), 0);
report_check('second piece equals the run by hand (cm^-3)', max(abs(results{2}.prof(end).C(:) - byHand2.prof(end).C(:))), 0);
fresh = KROGER.D3RP1D_TD(later, defects, rxns, [], [], options);
report_check('the second piece has the bulk Fermi level of its temperature (eV)', abs(results{2}.E_ref - fresh.E_ref), 0);
report_check('which differs from the first piece''s (eV)', double(results{2}.E_ref == results{1}.E_ref), 0);
k = find(strcmp(results{2}.names, 'M_{i}^{0}'), 1);
near = results{2}.prof(end).x_um < 0.05;
fprintf('  second piece: M_i^0 summed over the nodes within 50 nm %.12e, end J_total %.12e A/cm2, E_ref %.12f eV\n', sum(results{2}.prof(end).C(near, k)), results{2}.currents.J_total(end), results{2}.E_ref);
for r = 1:2
    status = {results{r}.checks.status};
    checkNames = {results{r}.checks.name};
    for name = {'Poisson residual', 'element conservation', 'charge conservation', 'current continuity'}
        report_check(sprintf('piece %d: check %s passes', r, name{1}), double(~strcmp(status{strcmp(checkNames, name{1})}, 'pass')), 0);
    end
end
rmdir(folder, 's');
