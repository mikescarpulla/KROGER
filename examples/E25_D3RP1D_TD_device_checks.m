%% E25_D3RP1D_TD_device_checks.m
% Device-level checks of KROGER.D3RP1D_TD ("KROGER.D3RP1D-TD") against closed
% forms, on the made-up AB semiconductor of E22 without its donors (p-type,
% 1e16 cm^-3 acceptors):
%   (a) ohmic contacts at both faces: a resistor, J = sigma*V/L; with a
%       series resistance equal to the wafer resistance the current halves
%   (b) its small-signal impedance at 10 GHz: Z = 1/(G + i*omega*C) with the
%       geometric capacitance C = eps/L (dielectric relaxation)
%   (c) the midgap-pinned left contact (Schottky contact for holes): the
%       Mott-Schottky slope of the 100 kHz C-V gives the acceptor density
%   (d) light: the Beer-Lambert generation integrates exactly to
%       Phi*(1 - R)*(1 - exp(-alpha*L)) from either face, and at short
%       circuit every photoelectron generated outside the Dirichlet half cell
%       of the contact node is collected (alpha = 1e6 cm^-1)
%   (e) the thermionic-emission velocity sqrt(kBT/(2*pi*m*))

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
parameters.donor_total_cm3 = 1e5;
parameters.donor_mobility_cm2_Vs = 0;
parameters.right_donor_concentration_cm3 = 1e5;
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
% the external circuit of the D3RP1D_TD runs: no series resistance, a 1 cm2 device
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
q = conditions.q;
epsilon = conditions.eps_r*conditions.eps0;

%% (a) resistor
fprintf('(a) resistor (ohmic at both faces)\n');
resistor = conditions;
resistor.EFs_ref = 'bulk';
resistor.bias_times_s = [0, 1e-9, 1e-6];
resistor.bias_voltages_V = [0, 0.1, 0.1];
resistor.t_out = [1e-9, 1e-7, 1e-6];
evalc('result = KROGER.D3RP1D_TD(resistor, defects, rxns);');
P = result.prof(end);
thickness = (P.x_um(end) - P.x_um(1))*1e-4;
middle = round(numel(P.x_um)/2);
conductance = q*(conditions.carrier_mu300(2)*P.C(middle, 2) + conditions.carrier_mu300(1)*P.C(middle, 1))/thickness;
report_check('J / (sigma*V/L) - 1', abs(result.currents.J_total(end)/(0.1*conductance) - 1), 1e-8);
report_check('continuity error of the total current', max(result.currents.continuity_error), 1e-10);
resistor.bias_series_resistance_ohm = 1/conductance;
evalc('result = KROGER.D3RP1D_TD(resistor, defects, rxns);');
report_check('with R_s = R: J / (sigma*V/(2L)) - 1', abs(result.currents.J_total(end)/(0.05*conductance) - 1), 1e-8);
report_check('with R_s = R: |V_device - V/2| (V)', abs(result.currents.V_device(end) - 0.05), 1e-9);

%% (b) impedance of the resistor
fprintf('\n(b) impedance of the resistor at 10 GHz\n');
frequency = 1e10;
sine = conditions;
sine.EFs_ref = 'bulk';
sine.bias_function = 'sine';
sine.bias_sine_offset_V = 0;
sine.bias_sine_amplitude_V = 1e-3;
sine.bias_sine_frequency_Hz = frequency;
sine.t_out = 4/frequency;
evalc('result = KROGER.D3RP1D_TD(sine, defects, rxns);');
Z = D3RP_small_signal_impedance(result, frequency);
expected = 1/(conductance + 1i*2*pi*frequency*epsilon/thickness);
report_check('|Z / (1/(G + i*omega*eps/L)) - 1|', abs(Z/expected - 1), 1e-2);
fprintf('  Z = %.4e %+.4ei ohm cm2\n', real(Z), imag(Z));

%% (c) Mott-Schottky
fprintf('\n(c) Schottky contact: Mott-Schottky doping from the 100 kHz C-V\n');
schottky = conditions;
schottky.t_out = logspace(-12, 0, 13);
evalc('equilibrium = KROGER.D3RP1D(schottky, defects, rxns);');
cv = D3RP_capacitance_voltage(schottky, defects, rxns, equilibrium, [0, 0.2, 0.4, 0.6], 1e5, 0.005, 1e-4);
fit = polyfit(cv.V, 1./cv.C.^2, 1);
doping = 2/(q*epsilon*fit(1));
report_check('Mott-Schottky doping / acceptor density - 1', abs(doping/parameters.acceptor_total_cm3 - 1), 0.02);
fprintf('  doping %.4e cm^-3\n', doping);

%% (d) light
fprintf('\n(d) light\n');
mesh = D3RP_mesh_from_nodes(equilibrium.prof(end).x_um*1e-4);
sides = {'left', 'right'};
for k = 1:2
    light = struct('light_photon_flux_cm2_s', 1e17, 'light_absorption_cm', 1e4, 'light_side', sides{k}, 'light_reflectance', 0.1);
    generation = D3RP_light_cell_generation(light, mesh, 0);
    total = 0.9e17*(1 - exp(-1e4*(mesh.x(end) - mesh.x(1))));
    report_check(sprintf('generation integral / Phi*(1 - R)*(1 - exp(-alpha*L)) - 1, light from the %s', sides{k}), abs(sum(generation)/total - 1), 1e-12);
end
lit = schottky;
lit.light_photon_flux_cm2_s = 1e17;
lit.light_absorption_cm = 1e6;
lit.light_times_s = [0, 1e-9, 1e-6];
lit.light_factors = [0, 1, 1];
lit.bias_times_s = 0;
lit.bias_voltages_V = 0;
lit.t_out = [1e-9, 1e-6];
evalc('result = KROGER.D3RP1D_TD(lit, defects, rxns, equilibrium);');
halfCell = 0.5*(mesh.x(2) - mesh.x(1));
electrons = result.currents.J_species_left(end, strcmp(result.names, 'e^{-}'))/(q*1e17);
report_check('collected photoelectrons / exp(-alpha*h0/2) - 1', abs(electrons/exp(-1e6*halfCell) - 1), 1e-6);
fprintf('  short-circuit current %.4e A/cm2 = %.3f q*Phi (holes lost to the contact: %.3f q*Phi)\n', result.currents.J_total(end), result.currents.J_total(end)/(q*1e17), result.currents.J_species_left(end, strcmp(result.names, 'h^{+}'))/(q*1e17));

%% (e) thermionic-emission velocity
fprintf('\n(e) thermionic-emission velocity\n');
expected = 100*sqrt(conditions.kB*300*q/(2*pi*0.3*9.1093837015e-31));
report_check('v_th(electrons) / sqrt(kBT/(2 pi m*)) - 1', abs(D3RP_thermionic_emission_velocity(conditions, 1)/expected - 1), 1e-12);
fprintf('  electrons %.3e cm/s, holes %.3e cm/s\n', D3RP_thermionic_emission_velocity(conditions, 1), D3RP_thermionic_emission_velocity(conditions, 2));
