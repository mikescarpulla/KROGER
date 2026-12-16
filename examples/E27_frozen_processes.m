%% E27_frozen_processes.m
% Frozen processes (conditions.frozen_processes, core/kinetic_frozen_processes.m):
% slow processes held fixed during a run, so that the solver can skip them.
%   (a) the kind of each reaction of the AB wafer of E22
%       (kinetic_reaction_kind.m): capture and emission are charge exchange,
%       e + h -> 0 is a band reaction
%   (b) freezing charge exchange gives exactly the run with those reactions
%       frozen in the rxns database, and freezing them by name does too
%   (c) freezing defect transport (drift-diffusion-reaction-Poisson, DDRP)
%       gives exactly the run with every defect in frozen_species_names
%   (d) with defect transport, charge exchange and defect reactions all
%       frozen the defects keep their profiles while the carriers move
%   (e) the problem checker refuses unknown fields and switches that are not
%       true or false
%   (f) with every defect frozen the run of (d) solves only the carriers and
%       the potential, with the defects as fixed charge (reduced
%       drift-diffusion-Poisson solve, D3RP_transient_frozen_defects.m); it
%       equals the solve of every species (reduced_solver = false)
% pyKROGER: tests/test_frozen_processes.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.bias_times_s = [0, 1e-9];
conditions.bias_voltages_V = [0, -0.5];
conditions.t_out = [1e-9, 1e-8];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
options.accept_warnings = true;

fprintf('(a) reaction kinds\n');
model = kinetic_network(defects, conditions, conditions.T_anneal, rxns);
wrong = 0;
for r = 1:model.R
    fprintf('  %-16s %s\n', model.rx.kind{r}, model.rx.label{r});
    isBand = strcmp(model.rx.label{r}, 'band-to-band: e + h -> 0');
    expected = 'charge_exchange';
    if isBand
        expected = 'band';
    end
    wrong = wrong + ~strcmp(model.rx.kind{r}, expected);
end
report_check('reactions of the wrong kind', wrong, 0);

fprintf('\n(b) frozen charge exchange\n');
byKind = conditions;
byKind.frozen_processes = struct('charge_exchange', true);
inDatabase = rxns;
isCharge = strcmp(model.rx.kind, 'charge_exchange');
inDatabase.frozen_rxns(model.rx.src(isCharge)) = true;
byName = conditions;
byName.frozen_processes = struct('reactions', {model.rx.label(isCharge)});
reference = KROGER.D3RP1D_TD(conditions, defects, inDatabase, [], [], options);
first = KROGER.D3RP1D_TD(byKind, defects, rxns, [], [], options);
second = KROGER.D3RP1D_TD(byName, defects, rxns, [], [], options);
differences = 0;
for k = 1:numel(reference.prof)
    differences = differences + ~isequal(first.prof(k).C, reference.prof(k).C) + ~isequal(second.prof(k).C, reference.prof(k).C);
end
differences = differences + ~isequal(first.currents.J_total, reference.currents.J_total) + ~isequal(second.currents.J_total, reference.currents.J_total);
report_check('outputs that differ from the rxns database run', differences, 0);

fprintf('\n(c) frozen defect transport (DDRP)\n');
isDefect = model.carrier == 0;
byNames = conditions;
byNames.frozen_species_names = model.names(isDefect);
bySwitch = conditions;
bySwitch.frozen_processes = struct('defect_transport', true);
reference = KROGER.D3RP1D_TD(byNames, defects, rxns, [], [], options);
first = KROGER.D3RP1D_TD(bySwitch, defects, rxns, [], [], options);
differences = ~isequal(first.currents.J_total, reference.currents.J_total);
for k = 1:numel(reference.prof)
    differences = differences + ~isequal(first.prof(k).C, reference.prof(k).C);
end
report_check('outputs that differ from frozen_species_names', differences, 0);

fprintf('\n(d) everything about the defects frozen\n');
allFrozen = conditions;
allFrozen.frozen_processes = struct('defect_transport', true, 'charge_exchange', true, 'defect_reactions', true);
result = KROGER.D3RP1D_TD(allFrozen, defects, rxns, [], [], options);
start = result.prof(1).C(:, isDefect);
largest = 0;
for k = 2:numel(result.prof)
    change = abs(result.prof(k).C(:, isDefect) - start)./max(start, 1);
    largest = max(largest, max(change(:)));
end
fprintf('  largest relative change of a defect: %.2e\n', largest);
report_check('defects keep their profiles (largest relative change below 1e-12)', double(~(largest < 1e-12)), 0);
carriersMove = ~all(abs(result.prof(end).C(:, 1) - result.prof(1).C(:, 1)) <= 1e-8*abs(result.prof(1).C(:, 1)));
report_check('the electrons move', double(~(carriersMove)), 0);

fprintf('\n(e) problem checker\n');
bad = conditions;
bad.frozen_processes = struct('charge_exchange', 'yes', 'frozen_transport', true);
report = D3RP_problem_check(bad, defects, rxns, 'D3RP1D_TD');
fprintf('  %s\n', report.errors{:});
report_check('errors for an unknown field and a switch that is not true or false', numel(report.errors), 2);

fprintf('\n(f) reduced drift-diffusion-Poisson solve against the solve of every species\n');
everySpecies = allFrozen;
everySpecies.frozen_processes.reduced_solver = false;
full = KROGER.D3RP1D_TD(everySpecies, defects, rxns, [], [], options);
largest = max(abs(full.currents.J_total - result.currents.J_total))/max(abs(full.currents.J_total));
for k = 1:numel(full.prof)
    change = abs(full.prof(k).C - result.prof(k).C)./max(abs(full.prof(k).C), 1);
    largest = max(largest, max(change(:)));
end
fprintf('  largest relative difference: %.2e\n', largest);
report_check('reduced solve equals the solve of every species (relative difference below 1e-8)', double(~(largest < 1e-8)), 0);
