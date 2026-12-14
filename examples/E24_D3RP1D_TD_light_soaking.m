%% E24_D3RP1D_TD_light_soaking.m
% Light soaking of the E22 wafer with KROGER.D3RP1D_TD ("KROGER.D3RP1D-TD").
% The workflow of the ASU device solvers for metastability (stress the device
% for a long time while its defects move, then "measure" its characteristics
% on the electronic time scale with the defect configuration fixed), with
% the device protocols of Driftfusion (light J-V, C-V from small-signal
% impedance).  The made-up AB wafer of E22 (p-type, 1e16 cm^-3 fixed
% acceptors, 0.9e16 cm^-3 mobile interstitial donors, midgap-pinned left
% contact = Schottky contact for holes, ohmic right contact) is illuminated
% through the left contact (1e17 photons cm^-2 s^-1, alpha = 1e4 cm^-1).
% 1) equilibrate in the dark (KROGER.D3RP1D, as E22);
% 2) measure with the donors frozen (conditions.frozen_species_names): light
%    J-V sweep (Voc, Jsc, fill factor) and dark C-V at 100 kHz
%    (Mott-Schottky);
% 3) light soak at open circuit (series resistance 1e40 ohm on 1 cm^2) for 1e3 s:
%    the photovoltage lowers the band bending and the donors move back
%    toward the left contact;
% 4) measure again.
% Checks: total current continuous; the J = 0 crossing of the frozen-donor
% light J-V equals the open-circuit voltage of a frozen-donor open-circuit
% run; the 100 kHz capacitance equals the quasi-static dQ/dV of the contact
% charge (the holes follow 100 kHz); at the end of the soak the net donor
% flux vanishes although M_i^+ and M_i^0 circulate (the photoelectrons turn
% M_i^+ into M_i^0 near the illuminated contact; M_i^0 diffuses away and is
% ionized again in the dark bulk).
% Set make_plots = true for the figure.

clear
clc
make_plots = false;
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
photonFlux = 1e17;
absorption = 1e4;
frozen = {'M_{i}^{+1}', 'M_{i}^{0}'};
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
% the external circuit of the D3RP1D_TD runs: no series resistance, a 1 cm2 device
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.t_out = logspace(-12, 5, 18);
evalc('equilibrium = KROGER.D3RP1D(conditions, defects, rxns);');
q = conditions.q;
epsilon = conditions.eps_r*conditions.eps0;
names = equilibrium.names;
family_donor = find(strcmp(equilibrium.fam_names, 'M_{i}'));
lit = conditions;
lit.light_photon_flux_cm2_s = photonFlux;
lit.light_absorption_cm = absorption;

fprintf('1-2) dark-equilibrated wafer, measured with the donors frozen\n');
before = D3RP_jv_light_measurement(equilibrium, 'before soaking', conditions, lit, defects, rxns, frozen, q, epsilon);

% open-circuit voltage of the frozen-donor wafer under light, for check (a)
openCircuit = lit;
openCircuit.frozen_species_names = frozen;
openCircuit.bias_times_s = 0;
openCircuit.bias_voltages_V = 0;
openCircuit.bias_series_resistance_ohm = 1e40;
openCircuit.t_out = logspace(-12, -3, 10);
evalc('frozenOpen = KROGER.D3RP1D_TD(openCircuit, defects, rxns, equilibrium);');

% quasi-static capacitance at 0.2 V (donors frozen, dark), for check (b)
charges = zeros(1, 2);
holdVoltages = [0.195, 0.205];
for k = 1:2
    holdConditions = conditions;
    holdConditions.frozen_species_names = frozen;
    holdConditions.bias_times_s = [0, 0, 1e-4];
    holdConditions.bias_voltages_V = [0, holdVoltages(k), holdVoltages(k)];
    holdConditions.t_out = 1e-4;
    evalc('held = KROGER.D3RP1D_TD(holdConditions, defects, rxns, equilibrium);');
    charges(k) = D3RP_contact_charge(held, epsilon);
end
C_quasi_static = abs(charges(2) - charges(1))/0.01;

fprintf('3) light soak at open circuit for 1e3 s (donors mobile)\n');
soak = lit;
soak.bias_times_s = 0;
soak.bias_voltages_V = 0;
soak.bias_series_resistance_ohm = 1e40;
soak.t_out = logspace(-12, 3, 31);
evalc('soaked = KROGER.D3RP1D_TD(soak, defects, rxns, equilibrium);');
fprintf('   open-circuit voltage: %+.4f V at %.0e s, %+.4f V after %.0e s\n', soaked.vR(2), soaked.t(2), soaked.vR(end), soaked.t(end));
after = D3RP_jv_light_measurement(soaked, 'after soaking ', conditions, lit, defects, rxns, frozen, q, epsilon);

fprintf('\nchecks\n');
report_check('continuity error of the total current, J-V before', max(before.jv.currents.continuity_error), 1e-8);
report_check('continuity error of the total current, soak', max(soaked.currents.continuity_error), 1e-8);
report_check('continuity error of the total current, J-V after', max(after.jv.currents.continuity_error), 1e-8);
report_check('|Voc(J-V) - V(open circuit)| (V), frozen donors', abs(before.Voc - frozenOpen.vR(end)), 2e-3);
report_check('C(100 kHz) / C(quasi-static dQ/dV) - 1 at 0.2 V', abs(before.cv.C(2)/C_quasi_static - 1), 1e-2);
P = soaked.prof(end);
ionized = P.flux(:, strcmp(names, 'M_{i}^{+1}'));
neutral = P.flux(:, strcmp(names, 'M_{i}^{0}'));
report_check('net donor flux / circulating M_i^+ flux at the end of the soak (all faces)', max(abs(ionized + neutral))/max(abs(ionized)), 1e-4);
fprintf('  circulating donor flux: M_i^+ %+.3e, M_i^0 %+.3e cm^-2 s^-1 at the right contact\n', ionized(end), neutral(end));
leftRegion = P.x_um < 0.5;
moved = trapz(P.x_um(leftRegion)*1e-4, P.Cfam(leftRegion, family_donor) - soaked.prof(1).Cfam(leftRegion, family_donor));
fprintf('  donors moved into the first 0.5 um during the soak: %.3e cm^-2\n', moved);
fprintf('  Voc %+.4f -> %+.4f V, FF %.3f -> %.3f, Mott-Schottky doping %.3e -> %.3e cm^-3\n', before.Voc, after.Voc, before.FF, after.FF, before.doping, after.doping);

if make_plots
    figure
    subplot(1, 3, 1)
    plot(before.V, before.J*1e3, after.V, after.J*1e3)
    ylim([-2*before.Jsc*1e3, 1.5*before.Jsc*1e3])
    xlabel('V (left vs right contact, V)')
    ylabel('J (mA/cm^2)')
    title('light J-V, donors frozen')
    legend('before soaking', 'after soaking')
    subplot(1, 3, 2)
    plot(before.cv.V, 1./before.cv.C.^2, 'o-', after.cv.V, 1./after.cv.C.^2, 'o-')
    xlabel('V (V)')
    ylabel('1/C^2 (cm^4/F^2)')
    title('dark C-V at 100 kHz, donors frozen')
    legend('before soaking', 'after soaking')
    subplot(1, 3, 3)
    for kp = [1, 11, 21, numel(soaked.prof)]
        semilogy(soaked.prof(kp).x_um, max(soaked.prof(kp).Cfam(:, family_donor), 1), 'DisplayName', sprintf('t = %.0e s', soaked.t(kp)))
        hold on
    end
    xlim([0 1.5])
    ylim([1e10 2e16])
    xlabel('x (um)')
    ylabel('M_i (cm^{-3})')
    title('donors during the soak')
    legend show
end
