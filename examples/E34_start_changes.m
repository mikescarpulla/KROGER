%% E34_start_changes.m
% Changes to the start of a problem stage (stage.add_at_start,
% D3RP/D3RP_start_changes.m; the new fields are off by default): a depth
% profile for the added concentrations, species set to their own average over
% a range, and the potential solved again for the new charge with both faces
% kept, so the stage starts with Gauss's law met at every interior node.  The
% AB wafer with a 1 eV Schottky barrier at -2 V:
%   (a) an add_at_start with only species, concentrations and range adds as
%       before
%   (b) e- and h+ set to their average over 0 .. 1 um, then 1e17 cm^-3 pairs
%       added with a profile (1 to 0.2 um, falling to 0 at 0.5 um), and the
%       potential solved again
%   (c) the checks of the new fields
%   (d) a problem run with the changed start: the checks pass, and the end
%       values for pyKROGER (tests/test_d3rp_start_changes.py)
% pyKROGER: tests/test_d3rp_start_changes.py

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
options.accept_warnings = true;
first = conditions;
first.bias_times_s = [0, 1e-9, 1e-7];
first.bias_voltages_V = [0, -2, -2];
first.t_out = 1e-7;
start = KROGER.D3RP1D_TD(first, defects, rxns, [], [], options);
P0 = start.prof(end);
x = reshape(P0.x_um, 1, []);
changes = struct();
changes.species = {'e^{-}', 'h^{+}'};
changes.concentrations_cm3 = [1e17, 1e17];
changes.x_from_um = 0;
changes.x_to_um = 0.5;
changes.profile_x_um = [0, 0.2, 0.5];
changes.profile_values = [1, 1, 0];
changes.average_species = {'e^{-}', 'h^{+}'};
changes.average_x_from_um = 0;
changes.average_x_to_um = 1;
changes.solve_poisson = true;

fprintf('\n(a) plain additions as before\n');
plain = struct('species', {{'M_{i}^{0}'}}, 'concentrations_cm3', 1e15, 'x_from_um', 0, 'x_to_um', 0.5);
changed = D3RP_start_changes(start, plain, conditions, defects);
k = find(strcmp(start.names, 'M_{i}^{0}'));
expected = P0.C;
inside = (x >= -1e-9) & (x <= 0.5 + 1e-9);
expected(inside, k) = expected(inside, k) + 1e15;
report_check('the concentrations (cm^-3)', max(max(abs(changed.prof(end).C - expected))), 0);
report_check('the potential is kept (V)', max(abs(changed.prof(end).psi - P0.psi)), 0);

fprintf('\n(b) average, profile and the potential solved again\n');
changed = D3RP_start_changes(start, changes, conditions, defects);
P = changed.prof(end);
shape = D3RP_start_changes_shape(changes, [0.1, 0.35, 0.6]);
report_check('the profile between and outside its points', max(abs(shape - [1, 0.5, 0])), 1e-15);
shape = D3RP_start_changes_shape(changes, x);
within = x <= 1 + 1e-9;
for name = {'e^{-}', 'h^{+}'}
    k = find(strcmp(start.names, name{1}));
    old = reshape(P0.C(:, k), 1, []);
    new = reshape(P.C(:, k), 1, []);
    value = trapz(x(within), old(within))/(x(find(within, 1, 'last')) - x(1));
    added = 1e17*shape.*(x <= 0.5 + 1e-9);
    nodes = within;
    nodes(1) = false;
    report_check(sprintf('%s: the average plus the profile (relative)', name{1}), max(abs(new(nodes) - (value + added(nodes)))./(value + added(nodes))), 1e-13);
    report_check(sprintf('%s: the contact node (held) and the nodes beyond 1 um unchanged', name{1}), max(abs([new(1) - old(1), new(~within) - old(~within)])), 0);
end
report_check('the face potentials are kept (V)', max(abs([P.psi(1) - P0.psi(1), P.psi(end) - P0.psi(end)])), 0);
sp = kinetic_species(defects, conditions, conditions.T_anneal, true);
charges = zeros(1, numel(start.names));
for s = 1:numel(start.names)
    charges(s) = sp.q(strcmp(sp.names, start.names{s}));
end
% Gauss's law at the interior nodes (units of kBT/q), as the checker writes it,
% with the new potential and with the old one
kT = conditions.kB*conditions.T_anneal;
epsilonkT = conditions.eps_r*conditions.eps0*kT;
xcm = x*1e-4;
J = numel(xcm);
h = diff(xcm);
volume = zeros(1, J);
volume(1:J-1) = volume(1:J-1) + h/2;
volume(2:J) = volume(2:J) + h/2;
scale = epsilonkT*([1./h, 0] + [0, 1./h]);
worst = zeros(1, 2);
potentials = {P.psi, P0.psi};
for w = 1:2
    dphi = diff(reshape(potentials{w}, 1, [])/kT);
    residual = zeros(1, J);
    residual(1:J-1) = residual(1:J-1) - epsilonkT*dphi./h;
    residual(2:J) = residual(2:J) + epsilonkT*dphi./h;
    residual = residual - conditions.q*volume.*reshape(P.C*charges(:), 1, []);
    worst(w) = max(abs(residual(2:J-1)./scale(2:J-1)));
end
solved = worst(1);
unsolved = worst(2);
fprintf('  Poisson residual (kBT/q): %.3e solved, %.3e with the old potential\n', solved, unsolved);
report_check('Gauss''s law at every interior node (kBT/q)', solved, 1e-9);
report_check('which the old potential misses (kBT/q)', double(unsolved < 1e-3), 0);
report_check('EC follows the potential (eV)', max(abs((P.EC(:) - P0.EC(:)) + (P.psi(:) - P0.psi(:)))), 1e-14);

fprintf('\n(c) the checks\n');
known = {'e^{-}', 'h^{+}'};
report_check('the changes pass', numel(D3RP_start_changes_problems(changes, known, 10)), 0);
problems = D3RP_start_changes_problems(struct(), known, 10);
report_check('an empty add_at_start changes nothing', double(isempty(problems) || isempty(strfind(problems{1}, 'changes nothing'))), 0);
bad = changes;
bad.profile_x_um = [0, 0.5, 0.2];
problems = D3RP_start_changes_problems(bad, known, 10);
report_check('a profile must increase', double(~any(~cellfun(@isempty, strfind(problems, 'x increasing')))), 0);
bad = changes;
bad.solve_poisson = 1;
problems = D3RP_start_changes_problems(bad, known, 10);
report_check('solve_poisson must be true or false', double(~any(~cellfun(@isempty, strfind(problems, 'true or false')))), 0);
bad = struct('average_species', {{'e^{-}'}}, 'average_x_from_um', 1, 'average_x_to_um', 1);
problems = D3RP_start_changes_problems(bad, known, 10);
report_check('an empty average range', double(~any(~cellfun(@isempty, strfind(problems, 'or is empty')))), 0);

fprintf('\n(d) a problem run with the changed start\n');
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
stage1 = moved;
stage1.name = 'bias';
stage1.output_times_s = 1e-7;
stage1.bias_times_s = [0, 1e-9, 1e-7];
stage1.bias_voltages_V = [0, -2, -2];
stage2 = moved;
stage2.name = 'after';
stage2.output_times_s = [1e-8, 1e-7];
stage2.bias_times_s = [0, 1e-9, 1e-7];
stage2.bias_voltages_V = [-2, -2, -2];
stage2.add_at_start = changes;
stage1.add_at_start = [];
problem = D3RP_problem_from_conditions(base, {stage1, stage2}, 'ab_defects.mat', 'ab_rxns.mat', 'AB start changes');
results = D3RP_problem_run(problem, folder, '', options);
after = results{2};
status = {after.checks.status};
checkNames = {after.checks.name};
for name = {'Poisson residual', 'element conservation', 'charge conservation', 'current continuity'}
    report_check(sprintf('check %s passes', name{1}), double(~strcmp(status{strcmp(checkNames, name{1})}, 'pass')), 0);
end
k = find(strcmp(after.names, 'e^{-}'));
xa = reshape(after.prof(end).x_um, 1, []);
near = xa <= 0.5 + 1e-9;
psi03 = interp1(xa, reshape(after.prof(end).psi, 1, []), 0.3);
fprintf('  start changes run: e^- summed within 0.5 um %.12e, end J_total %.12e A/cm2, psi at 0.3 um %.12e V\n', sum(after.prof(end).C(near, k)), after.currents.J_total(end), psi03);
rmdir(folder, 's');

