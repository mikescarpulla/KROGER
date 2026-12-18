%% E43_steady_interface_states.m
% Steady state (conditions.steady_state, the 1D.SS solver) with electronic
% interface states (conditions.interface_defects).  The occupancies of the
% states are unknowns of the steady residual: the total of each bin of
% states (the sum of its charge states) is held, as the conservation laws
% hold the totals of the bulk traps, and Newton solves it directly
% (D3RP/D3RP_steady_state.m).  Before December 2026 such runs went to a
% time integration to 1e12 s with no Newton check, which could take hours.
% The AB p/n junction (1 um p, 2 um n) with:
%   (a) donor states at the front contact that exchange electrons, at -1 V
%   (b) amphoteric states at the front contact that exchange electrons,
%       holes and electrons of the metal, at -1 V
%   (c) acceptor states at the p/n boundary that exchange electrons and
%       holes, at +1.6 V
% and with donor sheet species that capture electrons (conditions.interfaces,
% an interface reaction), at -1 V, whose steady state Newton solves with
% the total of the site held (before December 2026 it went to a time
% integration to 1e12 s that never ended at the front contact):
%   (d) at the front contact
%   (e) at the back contact
% Each steady state is checked against a time-dependent run held at the
% same bias to 1e4 s, and against pyKROGER.
% pyKROGER: tests/test_d3rp_steady_interface_states.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
NA = 1e17;
ND = 1e16;
parameters = D3RP_hypothetical_AB_parameters();
parameters.acceptor_total_cm3 = 1e5;
parameters.donor_total_cm3 = 1e5;
parameters.donor_mobility_cm2_Vs = 0;
parameters.right_donor_concentration_cm3 = 1e5;
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions = rmfield(conditions, 'thickness_um');
conditions.EFs_ref = {'bulk', 'bulk'};
conditions.carrier_vsat_cm_s = [NaN, NaN];
conditions.carrier_vsat_beta = [NaN, NaN];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.mesh_hmax_um = 0.02;
conditions.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND});
options.accept_warnings = true;

donor = struct();
donor.name = 's';
donor.location = 'left';
donor.kind = 'donor';
donor.sheet_density_cm2 = 1e10;
donor.center_below_Ec_eV = 0.5;
donor.capture_carriers = {'e^{-}'};
donor.capture_cross_section_cm2 = 1e-15;
amphoteric = struct();
amphoteric.name = 's';
amphoteric.location = 'left';
amphoteric.kind = 'amphoteric';
amphoteric.density_per_eV_cm2 = 1e12;
amphoteric.U_eV = 0.2;
amphoteric.neutral_level_below_Ec_eV = 1.2;
amphoteric.width_eV = 1.0;
amphoteric.bins = 6;
amphoteric.capture_carriers = {'e^{-}', 'h^{+}'};
amphoteric.capture_cross_section_cm2 = [1e-15, 1e-15];
amphoteric.metal_exchange_rate_s = 1e3;
acceptor = struct();
acceptor.name = 's';
acceptor.location = 1;
acceptor.kind = 'acceptor';
acceptor.sheet_density_cm2 = 1e11;
acceptor.center_below_Ec_eV = 0.6;
acceptor.capture_carriers = {'e^{-}', 'h^{+}'};
acceptor.capture_cross_section_cm2 = [1e-15, 1e-15];
labels = {'(a) donor states at the front contact, -1 V', '(b) amphoteric states at the front contact, -1 V', '(c) acceptor states at the p/n boundary, +1.6 V'};
entries = {donor, amphoteric, acceptor};
voltages = [-1, -1, 1.6];
% pyKROGER (tests/test_d3rp_steady_interface_states.py) gives these steady states
python_psi0 = [-1.7439750675215606, -1.7439750675215606, -1.7439750675215606];
python_J = 1.650227300347325;
python_states = {[9.999999999999994e+09, 0], ...
    [1.666666666666667e+11, 2.902229311985138e-06, 0, 1.666666666666649e+11, 1.830414609116815e-03, 0, 1.666666666655121e+11, 1.154586874021675e+00, 0, 1.666666659383775e+11, 7.282888543894005e+02, 1.523858372820541e-09, 1.666662072788018e+11, 4.593878643218176e+05, 5.529151570726754e-04, 1.663773964844205e+11, 2.892699626305326e+08, 2.196139358022779e+02], ...
    [9.926650064900029e+10, 7.334993498271716e+08]};
for k = 1:numel(entries)
    fprintf('\n%s\n', labels{k});
    steady = conditions;
    steady.steady_state = true;
    steady.bias_times_s = 0;
    steady.bias_voltages_V = voltages(k);
    steady.t_out = [1e-9, 1e-6];
    steady.interface_defects = entries{k};
    tic
    log = evalc('result = KROGER.D3RP1D_TD(steady, defects, rxns, [], [], options);');
    seconds = toc;
    report_check('the steady state takes less than 60 s (s)', double(seconds >= 60), 0);
    report_check('Newton solves it directly (no time integration)', double(isempty(strfind(log, 'Steady state (Newton)'))), 0);
    held = conditions;
    held.steady_state = false;
    held.bias_times_s = [0, 1e-6];
    held.bias_voltages_V = [0, voltages(k)];
    held.t_out = [1e-6, 1e4];
    held.interface_defects = entries{k};
    evalc('timed = KROGER.D3RP1D_TD(held, defects, rxns, [], [], options);');
    report_check('the potential is that of the run held to 1e4 s (V)', max(abs(result.prof(end).psi(:) - timed.prof(end).psi(:))), 1e-9);
    states = result.interface_states.density_cm2(:, end);
    total = sum(states);
    report_check('the state densities are those of the run held to 1e4 s (rel. to the total)', max(abs(states - timed.interface_states.density_cm2(:, end)))/total, 1e-7);
    report_check('psi at the front face is that of pyKROGER (V)', abs(result.prof(end).psi(1) - python_psi0(k)), 1e-9);
    report_check('the state densities are those of pyKROGER (rel. to the total)', max(abs(states(:)' - python_states{k}))/total, 1e-7);
    if k == 3
        report_check('the current is that of the run held to 1e4 s (rel.)', abs(result.currents.J_total(end) - timed.currents.J_total(end))/abs(timed.currents.J_total(end)), 1e-7);
        report_check('the current is that of pyKROGER (rel.)', abs(result.currents.J_total(end) - python_J)/python_J, 1e-7);
    end
end

% (d), (e): donor sheet species D^{+1} (1e12 cm^-2 at the start) that
% capture electrons of the semiconductor into D^{0}
sheet = struct();
sheet.name = 'donor sheet';
sheet.reservoir = 'metal';
sheet.sites = struct('name', 'D_site', 'density_cm2', 1e12);
sheet.sheet_species = struct('name', {'D^{+1}', 'D^{0}'}, 'charge', {1, 0}, 'site', {'D_site', 'D_site'}, 'standard_energy_eV', {0, 1.5}, 'initial_cm2', {1e12, 0});
sheet.reactions = struct('name', 'e capture', 'reactant_names', {{'D^{+1}@sheet', 'e^{-}@face'}}, 'product_names', {{'D^{0}@sheet'}}, 'rate_type', 'SRH', 'k0', 1e-15);
sheet_labels = {'(d) donor sheet species at the front contact, -1 V', '(e) donor sheet species at the back contact, -1 V'};
sheet_locations = {'left', 'right'};
% pyKROGER (tests/test_d3rp_steady_interface_states.py): psi at the front
% and back faces and the densities of D^{+1} and D^{0} (cm^-2)
python_psi_faces = [-1.7439750675215606, 1.0];
python_sheet = {[999999999999.9991, 0], [796890.2262995518, 999999203109.773]};
for k = 1:2
    fprintf('\n%s\n', sheet_labels{k});
    entry = sheet;
    entry.location = sheet_locations{k};
    steady = conditions;
    steady.steady_state = true;
    steady.bias_times_s = 0;
    steady.bias_voltages_V = -1;
    steady.t_out = [1e-9, 1e-6];
    steady.interfaces = {entry};
    tic
    log = evalc('result = KROGER.D3RP1D_TD(steady, defects, rxns, [], [], options);');
    seconds = toc;
    report_check('the steady state takes less than 60 s (s)', double(seconds >= 60), 0);
    report_check('Newton solves it directly (no time integration)', double(isempty(strfind(log, 'Steady state (Newton)'))), 0);
    held = conditions;
    held.steady_state = false;
    held.bias_times_s = [0, 1e-6];
    held.bias_voltages_V = [0, -1];
    held.t_out = [1e-6, 1e4];
    held.interfaces = {entry};
    evalc('timed = KROGER.D3RP1D_TD(held, defects, rxns, [], [], options);');
    report_check('the potential is that of the run held to 1e4 s (V)', max(abs(result.prof(end).psi(:) - timed.prof(end).psi(:))), 1e-9);
    densities = result.interface_states.sheet_species_density_cm2(:, end);
    report_check('the sheet densities are those of the run held to 1e4 s (rel. to the site)', max(abs(densities - timed.interface_states.sheet_species_density_cm2(:, end)))/1e12, 1e-7);
    report_check('psi at the faces is that of pyKROGER (V)', max(abs([result.prof(end).psi(1), result.prof(end).psi(end)] - python_psi_faces)), 1e-9);
    report_check('the sheet densities are those of pyKROGER (rel. to the site)', max(abs(densities(:)' - python_sheet{k}))/1e12, 1e-7);
end
