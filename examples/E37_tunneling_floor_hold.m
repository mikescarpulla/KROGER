%% E37_tunneling_floor_hold.m
% The held tunneling energy floor (conditions.solver.tunneling_floor_hold,
% D3RP/D3RP_schottky_tunneling_floor_hold.m; off by default).  The energy
% bins of the tunneling source run from a floor to the barrier top; a floor
% taken afresh at every step moves every bin a little, so near a contact
% that carries a large gross current the potential jumps at the start of
% every step by an amount that no smaller step removes, and at a tight rtol
% the steps stay small.  With the option the floor of the step before is
% kept while it lies inside the barrier, the integrand there is at most 1e-6
% of its peak and the energy range above it is at most 1.25 times the range
% above the fresh floor.
%   (a) which held floors are kept, on a 2 MV/cm triangular barrier
%   (b) off by default: the same run as without the field
%   (c) -2 V on the AB wafer with tunneling feedback for 1 us: the floor
%       changes far less often, and the run is the same within its error
% pyKROGER: tests/test_d3rp_tunneling_floor_hold.py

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
options.accept_warnings = true;

fprintf('\n(a) which held floors are kept\n');
x_nm = [(0:19)*0.1, 2*1.15.^(0:39)];
x_nm = x_nm(x_nm < 400);
barrier = 1.2 - 2e6*x_nm*1e-7;
EFn = -0.3*ones(size(x_nm));
plain = struct('schottky_tunneling_mass', 0.3, 'schottky_ifl_eps_r', 10, 'schottky_richardson_A_cm2K2', 36);
source = D3RP_schottky_tunneling_source(x_nm, barrier, EFn, 300, plain, [], false);
fresh = source.floor_eV;
shifts = [0, -0.05, -0.4, 0.1, 0.2, 0.3, -0.5, -40, 3];
expected = [true, true, true, true, true, false, false, false, false];
kept = false(size(shifts));
for k = 1:numel(shifts)
    kept(k) = D3RP_schottky_tunneling_floor_hold(x_nm, barrier, 300, plain, fresh + shifts(k), fresh) == fresh + shifts(k);
end
fprintf('  fresh floor %.6f eV; kept:%s\n', fresh, sprintf(' %d', kept));
report_check('kept while good, as in pyKROGER', sum(kept ~= expected), 0);
report_check('no held floor gives the fresh one', abs(D3RP_schottky_tunneling_floor_hold(x_nm, barrier, 300, plain, [], fresh) - fresh), 0);

run = conditions;
run.schottky_tunneling_feedback = true;
run.bias_times_s = [0, 1e-9, 1e-6];
run.bias_voltages_V = [0, -2, -2];
run.t_out = [1e-9, 1e-7, 1e-6];
run.bias_series_resistance_ohm = 0;
run.device_area_cm2 = 1;

fprintf('\n(b) off by default\n');
byDefaultConditions = run;
byDefaultConditions.solver = rmfield(byDefaultConditions.solver, 'tunneling_floor_hold');
evalc('byDefault = KROGER.D3RP1D_TD(byDefaultConditions, defects, rxns, [], [], options);');
off = run;
off.solver.tunneling_floor_hold = false;
evalc('withOff = KROGER.D3RP1D_TD(off, defects, rxns, [], [], options);');
report_check('the same steps and currents', max(abs([byDefault.currents.t(:) - withOff.currents.t(:); byDefault.currents.J_total(:) - withOff.currents.J_total(:)])), 0);

fprintf('\n(c) -2 V for 1 us with the floor held\n');
on = run;
on.solver.tunneling_floor_hold = true;
evalc('withOn = KROGER.D3RP1D_TD(on, defects, rxns, [], [], options);');
J_off = withOff.currents.J_tunneling(end);
J_on = withOn.currents.J_tunneling(end);
fprintf('  end tunneling current: %.12e A/cm2 fresh floor (%d steps), %.12e A/cm2 held (%d steps)\n', J_off, numel(withOff.currents.t), J_on, numel(withOn.currents.t));
report_check('the same end tunneling current (relative)', abs(J_on - J_off)/abs(J_off), 1e-5);
