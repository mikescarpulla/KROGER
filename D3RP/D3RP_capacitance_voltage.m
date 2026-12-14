function cv = D3RP_capacitance_voltage(conditions, defects, rxns, start, voltages_V, frequency_Hz, amplitude_V, hold_s, periods, run_options)
% C-V with KROGER.D3RP1D_TD: at each DC voltage, hold (step from the previous
% voltage, hold_s, default 1e-3 s) and superpose a sine of amplitude_V
% (default 5 mV) at frequency_Hz for periods periods (default 3).  Returns a
% struct with V, Z (ohm cm^2), C (F/cm^2: imag(1/Z)/omega, parallel
% equivalent circuit), G (S/cm^2: real(1/Z)) and last (the last sine run).
% The bias fields of conditions are replaced on local copies; use
% conditions.frozen_species_names for a fixed defect configuration.  The
% runs are quiet (evalc).  The problem check (D3RP_problem_check.m) runs once,
% on the first hold, before the quiet runs; run_options (optional struct) as
% in KROGER.D3RP1D_TD (accept_warnings, ask).
if nargin < 7
    amplitude_V = 0.005;
end
if nargin < 8
    hold_s = 1e-3;
end
if nargin < 9
    periods = 3;
end
if nargin < 10 || isempty(run_options)
    run_options = struct();
end
quietOptions = run_options;
quietOptions.check_problem = false;
base = conditions;
removed = {'bias_function', 'bias_breakpoints_s', 'bias_dt_max_s', 'bias_times_s', 'bias_voltages_V'};
for k = 1:numel(removed)
    if isfield(base, removed{k})
        base = rmfield(base, removed{k});
    end
end
state = start;
V_previous = start.vR(end);
voltages_V = reshape(voltages_V, 1, []);
Z = zeros(size(voltages_V));
for k = 1:numel(voltages_V)
    V_dc = voltages_V(k);
    holdConditions = base;
    holdConditions.bias_times_s = [0, 0, hold_s];
    holdConditions.bias_voltages_V = [V_previous, V_dc, V_dc];
    holdConditions.t_out = hold_s;
    sine = base;
    sine.bias_function = 'sine';
    sine.bias_sine_offset_V = V_dc;
    sine.bias_sine_amplitude_V = amplitude_V;
    sine.bias_sine_frequency_Hz = frequency_Hz;
    sine.t_out = periods/frequency_Hz;
    if k == 1
        report = D3RP_problem_check(holdConditions, defects, rxns, 'D3RP1D_TD', start);
        D3RP_problem_check_decide(report, 'D3RP_capacitance_voltage', run_options);
    end
    evalc('state = KROGER.D3RP1D_TD(holdConditions, defects, rxns, state, [], quietOptions);');
    evalc('result = KROGER.D3RP1D_TD(sine, defects, rxns, state, [], quietOptions);');
    Z(k) = D3RP_small_signal_impedance(result, frequency_Hz, min(2, periods));
    V_previous = V_dc;
end
admittance = 1./Z;
cv.V = voltages_V;
cv.Z = Z;
cv.C = imag(admittance)/(2*pi*frequency_Hz);
cv.G = real(admittance);
cv.last = result;
end
