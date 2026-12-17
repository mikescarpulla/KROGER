%% E36_current_step_control.m
% The terminal current in the time-step control (conditions.solver.
% current_step_control, D3RP/D3RP_transient.m; off by default).  The step's
% current is compared with its extrapolation from the steps before; the part
% of the difference within the currents' own uncertainty (their spread
% between the faces, the spread of the steps extrapolated weighted by their
% Lagrange weights) is not counted, so a current that the Newton tolerance
% leaves unresolved (near zero against large drift and diffusion currents)
% no longer drives the step below dt_min.
%   (a) off by default: the same run as without the field
%   (b) 2 V on the AB wafer for 1 us: with the control the end current is
%       within 15 % of the converged value (rtol 2e-6), without it ~2.5x low
%   (c) at zero bias, where the current is only noise, the run with the
%       control finishes
% pyKROGER: tests/test_d3rp_current_step_control.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
% the loose tolerance (the default before December 2026), where the end
% current is far off without the control; at the default 1e-3 it is 12 % low
conditions.solver.rtol = 0.02;
options.accept_warnings = true;
evalc('start = KROGER.D3RP1D(conditions, defects, rxns, [], options);');
converged = 4.633e-6;
run = conditions;
run.bias_times_s = [0, 1e-9, 1e-6];
run.bias_voltages_V = [0, 2, 2];
run.t_out = [1e-9, 1e-7, 1e-6];
run.bias_series_resistance_ohm = 0;
run.device_area_cm2 = 1;

fprintf('\n(a) off by default\n');
plain = run;
plain.solver = rmfield(plain.solver, 'current_step_control');
evalc('byDefault = KROGER.D3RP1D_TD(plain, defects, rxns, start, [], options);');
off = run;
off.solver.current_step_control = false;
evalc('withOff = KROGER.D3RP1D_TD(off, defects, rxns, start, [], options);');
report_check('the same steps and currents', max(abs([byDefault.currents.t(:) - withOff.currents.t(:); byDefault.currents.J_total(:) - withOff.currents.J_total(:)])), 0);

fprintf('\n(b) 2 V for 1 us\n');
on = run;
on.solver.current_step_control = true;
evalc('withOn = KROGER.D3RP1D_TD(on, defects, rxns, start, [], options);');
J_off = withOff.currents.J_total(end);
J_on = withOn.currents.J_total(end);
fprintf('  end current: %.7e A/cm2 without the control (%d steps), %.7e A/cm2 with it (%d steps)\n', J_off, numel(withOff.currents.t), J_on, numel(withOn.currents.t));
report_check('without the control the end current is far off', double(abs(J_off - converged) <= 0.5*converged), 0);
report_check('with it within 15 % of converged (relative)', abs(J_on - converged)/converged, 0.15);

fprintf('\n(c) zero bias with the control\n');
zero = on;
zero.bias_voltages_V = [0, 0, 0];
finished = true;
try
    evalc('atZero = KROGER.D3RP1D_TD(zero, defects, rxns, start, [], options);');
    fprintf('  %d steps, end current %.3e A/cm2\n', numel(atZero.currents.t), atZero.currents.J_total(end));
catch err
    finished = false;
    fprintf('  %s\n', err.message);
end
report_check('the run finishes', double(~finished), 0);
