function data = D3RP_jv_light_measurement(state, label, conditions, lit, defects, rxns, frozen, q, epsilon)
% Measurement of example E24 (KROGER.D3RP1D_TD) on a state with the species
% frozen fixed in place: light J-V sweep 0 -> +0.5 -> -0.8 -> 0 V at 10 V/s
% (conditions lit, with the light) giving Voc, Jsc and the fill factor, and
% dark C-V at 100 kHz (D3RP_capacitance_voltage.m) giving the Mott-Schottky
% doping; prints one summary line.
sweep = lit;
sweep.frozen_species_names = frozen;
[sweep.bias_times_s, sweep.bias_voltages_V] = D3RP_bias_table_cyclic_sweep(state.vR(end), [0.5, -0.8], 10);
sweep.t_out = sweep.bias_times_s(2:end);
evalc('jv = KROGER.D3RP1D_TD(sweep, defects, rxns, state);');
currents = jv.currents;
down = (currents.t > sweep.bias_times_s(2)) & (currents.t <= sweep.bias_times_s(3));
V = currents.V_applied(down);
J = currents.J_total(down);
k = find(diff(sign(J)) ~= 0, 1);
Voc = V(k) - J(k)*(V(k + 1) - V(k))/(J(k + 1) - J(k));
Jsc = interp1(V, J, 0);
power = -J.*V;
fillFactor = max(power)/(Jsc*abs(Voc));
dark = conditions;
dark.frozen_species_names = frozen;
cv = D3RP_capacitance_voltage(dark, defects, rxns, state, [0, 0.2, 0.4, 0.6], 1e5, 0.005, 1e-4);
fit = polyfit(cv.V, 1./cv.C.^2, 1);
doping = 2/(q*epsilon*fit(1));
fprintf('%s: Voc = %+.4f V, Jsc = %.3f mA/cm2, FF = %.3f, C(0 V) = %.2f nF/cm2, Mott-Schottky doping = %.3e cm^-3\n', label, Voc, Jsc*1e3, fillFactor, cv.C(1)*1e9, doping);
data.jv = jv;
data.V = V;
data.J = J;
data.Voc = Voc;
data.Jsc = Jsc;
data.FF = fillFactor;
data.cv = cv;
data.doping = doping;
end
