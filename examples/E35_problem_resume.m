%% E35_problem_resume.m
% Resuming a problem run from its saved stages (D3RP_problem_run.m with
% run_options.resume = true and a save prefix; off by default): the stages
% whose files are already there are loaded instead of run, and the run goes
% on from the last one loaded with the same result as a run from the start.
% The AB wafer with a 1 eV Schottky barrier, three bias stages:
%   (a) a run from the start, saving every stage
%   (b) resumed with every file there: nothing runs, the same results
%   (c) the files of stages 2 and 3 removed (a run stopped after stage 1):
%       stages 2 and 3 run from the saved stage 1, the same results
%   (d) a file of another stage is not used
%   (e) a file run with other conditions is not used
% pyKROGER: tests/test_d3rp_problem_resume.py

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
folder = tempname();
mkdir(folder);
save(fullfile(folder, 'ab_defects.mat'), 'defects');
save(fullfile(folder, 'ab_rxns.mat'), 'rxns');
base = conditions;
sections = D3RP_problem_sections();
moved = struct();
for field = [{'t_out'}, setdiff(sections.stage, sections.material, 'stable')]
    if isfield(base, field{1})
        if ~strcmp(field{1}, 't_out')
            moved.(field{1}) = base.(field{1});
        end
        base = rmfield(base, field{1});
    end
end
names = {'bias', 'hold', 'back'};
times = {1e-7, [1e-7, 2e-7], 1e-7};
voltages = {[0, -2, -2], [-2, -1, -1], [-1, 0, 0]};
stages = cell(1, 3);
for k = 1:3
    stage = moved;
    stage.name = names{k};
    stage.output_times_s = times{k};
    stage.bias_times_s = [0, 1e-9, max(times{k})];
    stage.bias_voltages_V = voltages{k};
    stages{k} = stage;
end
problem = D3RP_problem_from_conditions(base, stages, 'ab_defects.mat', 'ab_rxns.mat', 'AB resume');
prefix = fullfile(folder, 'ab');
options.accept_warnings = true;

fprintf('\n(a) a run from the start\n');
full = D3RP_problem_run(problem, folder, prefix, options);
fprintf('  end J_total of stage 3 %.12e A/cm2\n', full{3}.currents.J_total(end));

fprintf('\n(b) resumed with every file there\n');
options.resume = true;
text = evalc('again = D3RP_problem_run(problem, folder, prefix, options);');
report_check('three stages loaded', abs(numel(strfind(text, '(resume)')) - 3), 0);
worst = 0;
for k = 1:3
    worst = max([worst, max(abs(again{k}.prof(end).C(:) - full{k}.prof(end).C(:))), max(abs(again{k}.currents.J_total(:) - full{k}.currents.J_total(:)))]);
end
report_check('the same results', worst, 0);

fprintf('\n(c) the files of stages 2 and 3 removed\n');
delete([prefix '_stage2.mat']);
delete([prefix '_stage3.mat']);
text = evalc('resumed = D3RP_problem_run(problem, folder, prefix, options);');
report_check('one stage loaded', abs(numel(strfind(text, '(resume)')) - 1), 0);
worst = 0;
for k = 1:3
    worst = max([worst, max(abs(resumed{k}.prof(end).C(:) - full{k}.prof(end).C(:))), max(abs(resumed{k}.currents.J_total(:) - full{k}.currents.J_total(:)))]);
end
report_check('the same results', worst, 0);

fprintf('\n(d) a file of another stage is not used\n');
changed = problem;
changed.stages{2}.name = 'other';
text = evalc('D3RP_problem_run(changed, folder, prefix, options);');
report_check('only stage 1 loaded', abs(numel(strfind(text, '(resume)')) - 1), 0);

fprintf('\n(e) a file run with other conditions (another stage drive) is not used\n');
fresh = rmfield(options, 'resume');
evalc('D3RP_problem_run(problem, folder, prefix, fresh);');
other = problem;
other.stages{2}.bias_voltages_V = [-2 -1.5 -1.5];
text = evalc('D3RP_problem_run(other, folder, prefix, options);');
report_check('only stage 1 loaded', abs(numel(strfind(text, '(resume)')) - 1), 0);
failed = false;
try
    D3RP_problem_run(problem, folder, '', options);
catch err
    failed = ~isempty(strfind(err.message, 'resume needs save_prefix'));
end
report_check('resume needs a save prefix', double(~failed), 0);
rmdir(folder, 's');
