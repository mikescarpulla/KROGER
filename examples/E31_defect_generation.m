%% E31_defect_generation.m
% Generation of defects during a stage (conditions.defect_generation,
% D3RP/D3RP_defect_generation_*.m; off by default): a source of chosen
% species with a depth profile and a time table, for example the Frenkel
% pairs an ion beam makes while it is on.  The AB wafer with a 1 eV Schottky
% barrier at -2 V, with X_B^{0} made at 1e21 cm^-3 s^-1 in the first um for
% the first 0.2 us:
%   (a) the control-volume integrals add up to the profile's integral on
%       any mesh
%   (b) the time table: the source is on up to 0.2 us (left-continuous) and
%       off after it
%   (c) the problem checks: a net charge warning, unknown species and a
%       steady-state stage are errors
%   (d) the run: X_B grows by what the source made (the dopant total keeper
%       counts it), the checks pass, and the end values for pyKROGER
%       (tests/test_d3rp_defect_generation.py)
% pyKROGER: tests/test_d3rp_defect_generation.py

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
conditions.bias_times_s = [0, 1e-9, 1e-6];
conditions.bias_voltages_V = [0, -2, -2];
conditions.t_out = [1e-9, 1e-7, 1e-6];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
options.accept_warnings = true;
source = struct();
source.species = {'X_{B}^{0}'};
source.rate_cm3_s = 1e21;
source.x_from_um = 0;
source.x_to_um = 1;
source.times_s = [0, 2e-7, 2e-7, 1e-6];
source.factors = [1, 1, 0, 0];
source.name = 'X_B pairs';
made = conditions;
made.defect_generation = source;

fprintf('\n(a) the control-volume integrals\n');
xTable = [1e-5, 1e-4, 3e-4, 6e-4];
values = [0, 2, 1, 0];
exact = trapz(xTable, values);
for nodes = {linspace(0, 1e-3, 11), [0, 1e-6, 3e-6, logspace(-5, -3, 30)]}
    cells = D3RP_profile_cell_integrals(xTable, values, nodes{1});
    report_check('the cells add up to the integral (relative, below 1e-13)', double(~(abs(sum(cells) - exact)/exact < 1e-13)), 0);
end

fprintf('\n(b) the time table\n');
model = kinetic_network(defects, made, made.T_anneal, rxns);
setup = D3RP_defect_generation_setup(model, made);
k = find(strcmp(model.names, 'X_{B}^{0}'), 1);
x = linspace(0, 1e-3, 21);
at = @(t) sum(D3RP_defect_generation_source(setup, x, t), 2);
total = at(1e-7);
report_check('1e21 cm^-3 s^-1 over 1 um is 1e17 cm^-2 s^-1 (relative, below 1e-13)', double(~(abs(total(k) - 1e17)/1e17 < 1e-13)), 0);
total = at(2e-7);
report_check('still on at 0.2 us', double(~(abs(total(k) - 1e17)/1e17 < 1e-13)), 0);
total = at(3e-7);
report_check('off after 0.2 us', total(k), 0);
report_check('the jump time', abs(setup.jump_times - 2e-7), 0);
report_check('no unchecked source without the field', double(~(isempty(D3RP_defect_generation_setup(model, conditions)))), 0);

fprintf('\n(c) the problem checks\n');
report = D3RP_problem_check(made, defects, rxns, 'D3RP1D_TD');
report_check('no message for the X_B source', double(any(~cellfun(@isempty, strfind([report.errors, report.warnings], 'defect_generation')))), 0);
charged = made;
charged.defect_generation = struct('species', {{'M_{i}^{+1}'}}, 'rate_cm3_s', 1e20);
report = D3RP_problem_check(charged, defects, rxns, 'D3RP1D_TD');
report_check('net charge is a warning', double(~(any(~cellfun(@isempty, strfind(report.warnings, 'net charge'))))), 0);
charged.defect_generation = struct('species', {{'no such defect'}}, 'rate_cm3_s', 1e20);
report = D3RP_problem_check(charged, defects, rxns, 'D3RP1D_TD');
report_check('an unknown species is an error', double(~(any(~cellfun(@isempty, strfind(report.errors, 'not a species'))))), 0);
charged.defect_generation = source;
charged.steady_state = true;
report = D3RP_problem_check(charged, defects, rxns, 'D3RP1D_TD');
report_check('a steady-state stage is an error', double(~(any(~cellfun(@isempty, strfind(report.errors, 'steady-state'))))), 0);

fprintf('\n(d) the run\n');
result = KROGER.D3RP1D_TD(made, defects, rxns, [], [], options);
kx = [find(strcmp(result.names, 'X_{B}^{0}'), 1), find(strcmp(result.names, 'X_{B}^{-1}'), 1)];
xc = result.prof(1).x_um(:)*1e-4;
volume = zeros(numel(xc), 1);
volume(1:end-1) = volume(1:end-1) + diff(xc)/2;
volume(2:end) = volume(2:end) + diff(xc)/2;
startX = sum(result.prof(1).C(:, kx), 2);
endX = sum(result.prof(end).C(:, kx), 2);
inside = 2:numel(xc) - 1;
madeInside = (endX(inside) - startX(inside))'*volume(inside);
generated = result.currents.generated(end, kx(1));
near = result.prof(end).x_um < 0.05;
fprintf('  X_B made in the interior nodes: %.12e cm^-2\n', generated);
fprintf('  X_B^{-1} summed over the nodes within 50 nm: %.12e\n', sum(result.prof(end).C(near, kx(2))));
fprintf('  end J_total %.12e A/cm2\n', result.currents.J_total(end));
expected = 1e21*2e-7*(1e-4 - 0.5*(xc(2) - xc(1)));
report_check('made in the interior: rate*time*(1 um less half the first cell) (relative, below 1e-12)', double(~(abs(generated - expected)/expected < 1e-12)), 0);
report_check('the interior content grew by that (relative, below 1e-8)', double(~(abs(madeInside - generated)/generated < 1e-8)), 0);
whole = (endX - startX)'*volume;
report_check('the whole wafer grew by rate*time*1 um (relative, below 1e-8)', double(~(abs(whole - 2e10)/2e10 < 1e-8)), 0);
status = {result.checks.status};
checkNames = {result.checks.name};
for name = {'Poisson residual', 'charge balance', 'element conservation', 'charge conservation', 'current continuity'}
    report_check(sprintf('check %s passes', name{1}), double(~(strcmp(status{strcmp(checkNames, name{1})}, 'pass'))), 0);
end
