%% E28_steady_state.m
% The steady state solver 1D.SS (conditions.steady_state = true,
% D3RP/D3RP_steady_state.m): KROGER.D3RP1D_TD starts from the steady state at
% the drive of t = 0 (bias and light) instead of the equilibrium at 0 V.
% The AB wafer of E22 under light at a reverse bias of 0.5 V through 10 ohm:
%   (a) with defect transport frozen, the steady state equals the end of a
%       transient run to 1e6 s, and the transient from it stays there
%   (b) the same with mobile ions
%   (c) with the ions closed in the wafer (no exchange at the surfaces) the
%       amount of the ions in the wafer is a conservation law, held at its
%       value of the start, while the light moves them
%   (d) forced continuation in the drive and forced time integration
%       (pseudo-transient) give the same steady state
%   (e) KROGER.solve('1D.SS', ...) is the same run
%   (f) with a 1 eV Schottky barrier, tunneling feedback and trap-assisted
%       tunneling on (one tunneling floor per barrier), the steady state is
%       the state a transient run to 1e5 s reaches
% pyKROGER: tests/test_d3rp_steady_state.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.bias_series_resistance_ohm = 10;
conditions.device_area_cm2 = 1;
conditions.light_photon_flux_cm2_s = 1e17;
conditions.light_absorption_cm = 1e4;
options.accept_warnings = true;
steady = conditions;
steady.bias_times_s = 0;
steady.bias_voltages_V = -0.5;
steady.t_out = 1e-3;
steady.steady_state = true;
transient = conditions;
transient.bias_times_s = [0, 1e-6];
transient.bias_voltages_V = [0, -0.5];
transient.t_out = [1e-6, 1e2, 1e6];

labels = {'(a) frozen defect transport', '(b) mobile ions'};
for m = 1:2
    fprintf('\n%s: steady state against a transient run to 1e6 s\n', labels{m});
    s = steady;
    t = transient;
    if m == 1
        s.frozen_processes = struct('defect_transport', true);
        t.frozen_processes = struct('defect_transport', true);
    end
    resultSteady = KROGER.D3RP1D_TD(s, defects, rxns, [], [], options);
    resultTransient = KROGER.D3RP1D_TD(t, defects, rxns, [], [], options);
    fprintf('  %s, %d Newton iterations, largest scaled residual %.1e\n', resultSteady.steady_state.method, resultSteady.steady_state.newton_iterations, resultSteady.steady_state.relative_residual);
    difference = max(max(abs(resultSteady.prof(1).C - resultTransient.prof(end).C)./(abs(resultTransient.prof(end).C) + 1e8)));
    fprintf('  largest relative difference %.2e; V on the resistor %.10f and %.10f (kT/q)\n', difference, resultSteady.vR(1), resultTransient.vR(end));
    report_check('steady state equals the end of the transient (below 1e-7)', double(~(difference < 1e-7)), 0);
    drift = max(max(abs(resultSteady.prof(end).C - resultSteady.prof(1).C)./(abs(resultSteady.prof(1).C) + 1e8)));
    report_check('the transient from the steady state stays there (below 1e-8)', double(~(drift < 1e-8)), 0);
end

fprintf('\n(c) ions closed in the wafer\n');
closed = steady;
closed.ambient_right = NaN(1, 4);
resultClosed = KROGER.D3RP1D_TD(closed, defects, rxns, [], [], options);
fprintf('  laws: %s\n', strjoin(resultClosed.steady_state.laws, '; '));
dark = conditions;
dark.ambient_right = NaN(1, 4);
dark.light_photon_flux_cm2_s = 0;
dark.bias_times_s = 0;
dark.bias_voltages_V = 0;
dark.t_out = 1e-12;
resultStart = KROGER.D3RP1D_TD(dark, defects, rxns, [], [], options);
ions = find(strcmp(resultClosed.names, 'M_{i}^{+1}') | strcmp(resultClosed.names, 'M_{i}^{0}'));
x_cm = resultClosed.prof(1).x_um*1e-4;
litAmount = trapz(x_cm, sum(resultClosed.prof(1).C(:, ions), 2));
startAmount = trapz(x_cm, sum(resultStart.prof(1).C(:, ions), 2));
fprintf('  ions in the wafer %.10e cm^-2 at the start, %.10e cm^-2 under light\n', startAmount, litAmount);
report_check('amount of the ions held (relative difference below 1e-6)', double(~(abs(litAmount - startAmount)/startAmount < 1e-6)), 0);
moved = max(abs(resultClosed.prof(1).C(:, ions(1)) - resultStart.prof(1).C(:, ions(1))));
report_check('the light moved the ions', double(~(moved > 1e9)), 0);

fprintf('\n(d) forced continuation and pseudo-transient\n');
frozen = steady;
frozen.frozen_processes = struct('defect_transport', true);
frozen.solver.steady_state_method = 'continuation';
byContinuation = KROGER.D3RP1D_TD(frozen, defects, rxns, [], [], options);
frozen.solver.steady_state_method = 'pseudo-transient';
byTime = KROGER.D3RP1D_TD(frozen, defects, rxns, [], [], options);
fprintf('  %s and %s\n', byContinuation.steady_state.method, byTime.steady_state.method);
difference = max(max(abs(byTime.prof(1).C - byContinuation.prof(1).C)./(abs(byContinuation.prof(1).C) + 1e8)));
fprintf('  largest relative difference %.2e\n', difference);
report_check('the two paths agree (below 1e-7)', double(~(difference < 1e-7)), 0);

fprintf('\n(e) KROGER.solve(''1D.SS'')\n');
byName = steady;
byName.steady_state = false;
byName.frozen_processes = struct('defect_transport', true);
resultByName = KROGER.solve('1D.SS', byName, defects, rxns, options);
direct = steady;
direct.frozen_processes = struct('defect_transport', true);
resultDirect = KROGER.D3RP1D_TD(direct, defects, rxns, [], [], options);
difference = max(max(abs(resultByName.prof(1).C - resultDirect.prof(1).C)));
report_check('the run by name is the direct run', difference, 0);

fprintf('\n(f) tunneling feedback and trap-assisted tunneling (1 eV barrier, no light)\n');
[tunneling, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
tunneling.EFs_ref = {'Ec', 'bulk'};
tunneling.EFs_left_eV = 1.0;
tunneling.schottky_tunneling_mass = 0.3;
tunneling.schottky_ifl_eps_r = 10;
tunneling.schottky_richardson_A_cm2K2 = 41;
tunneling.mesh_h0_nm = 0.2;
tunneling.schottky_trap_tunneling_reactions = {rxns.rxn_names{1}, rxns.rxn_names{3}};
tunneling.trap_field_enhancement_reactions = {rxns.rxn_names{1}, rxns.rxn_names{3}};
tunneling.schottky_tunneling_feedback = true;
tunneling.bias_series_resistance_ohm = 10;
tunneling.device_area_cm2 = 1;
tunneling.frozen_processes = struct('defect_transport', true);
s = tunneling;
s.bias_times_s = 0;
s.bias_voltages_V = -0.5;
s.t_out = 1e-3;
s.steady_state = true;
t = tunneling;
t.bias_times_s = [0, 1e-6];
t.bias_voltages_V = [0, -0.5];
t.t_out = [1e-6, 1e2, 1e5];
% the transient that the steady state is compared with converges every
% Newton fully: with the default solver.newton_floor (1e-5) a step whose
% update stalls below it is accepted, and in this run such steps let M_i
% drift by 5e-5 at a node near the back contact (whether a step stalls
% depends on round-off, so it differs between MATLAB and Python)
t.solver.newton_floor = 1e-9;
resultSteady = KROGER.D3RP1D_TD(s, defects, rxns, [], [], options);
resultTransient = KROGER.D3RP1D_TD(t, defects, rxns, [], [], options);
difference = max(max(abs(resultSteady.prof(1).C - resultTransient.prof(end).C)./(abs(resultTransient.prof(end).C) + 1e8)));
fprintf('  largest relative difference %.2e; V on the resistor %.10f and %.10f (kT/q)\n', difference, resultSteady.vR(1), resultTransient.vR(end));
report_check('steady state with tunneling feedback converged', double(~(resultSteady.steady_state.converged)), 0);
report_check('it equals the end of the transient (below 1e-5)', double(~(difference < 1e-5)), 0);
