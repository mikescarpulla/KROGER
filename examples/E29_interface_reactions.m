%% E29_interface_reactions.m
% Interfaces at the faces (conditions.interfaces,
% D3RP/D3RP_interface_reactions_build.m): sheet species on interface sites,
% interface reactions with the bulk species at the face, the carriers of the
% metal and the reservoirs, and dipole sheet species that step the contact
% potential.  The AB wafer at -2 V with no exchange of M with the ambient:
% M_i^{+1} reaching the Schottky contact is trapped on an interface site as
% M_s^{+1}, which takes an electron from the metal (M_s^{0}).
%   (a) the problem checker accepts the balanced reactions and names the
%       ones that do not balance (interface sites, charge)
%   (b) the trapped M stays in the element totals: bulk + sheet M is
%       conserved
%   (c) M_s^{0} as a dipole (0.5 nm, eps_r 2) steps the contact potential by
%       its densities, which lowers the Schottky barrier by the same amount
% pyKROGER: tests/test_d3rp_interface_reactions.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = 1.0;
conditions.surface_exchange_flag = 'Robin';
conditions.surface_velocity_cm_s = 0;
conditions.bias_times_s = [0, 1e-9, 1e-6];
conditions.bias_voltages_V = [0, -2, -2];
conditions.t_out = [1e-9, 1e-7, 1e-6];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
options.accept_warnings = true;

face = struct();
face.name = 'M trap';
face.location = 'left';
face.reservoir = 'metal';
face.sites = struct('name', 'M_site', 'density_cm2', 1e14);
trapped = struct('name', 'M_{s}^{+1}', 'charge', 1, 'site', 'M_site', 'elements', struct('M', 1), 'standard_energy_eV', -1.0);
neutral = trapped;
neutral.name = 'M_{s}^{0}';
neutral.charge = 0;
neutral.standard_energy_eV = -0.5;
face.sheet_species = {trapped, neutral};
trapping = struct('name', 'M trapping', 'reactant_names', {{'M_{i}^{+1}@face', 'M_site@sheet'}}, 'product_names', {{'M_{s}^{+1}@sheet'}}, 'rate_type', 'velocity', 'k0', 1e2, 'kb_mode', 'irreversible');
metalElectron = struct('name', 'metal electron', 'reactant_names', {{'M_{s}^{+1}@sheet', 'e^{-}@metal'}}, 'product_names', {{'M_{s}^{0}@sheet'}}, 'rate_type', 'arrhenius', 'k0', 1e6);
face.reactions = {trapping, metalElectron};

fprintf('\n(a) problem checker\n');
checked = conditions;
checked.interfaces = {face};
report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD', []);
errors = report.errors(~cellfun(@isempty, strfind(report.errors, 'interfaces')));
report_check('balanced interface reactions give no errors', double(~(isempty(errors))), 0);
unbalanced = face;
wrongTrapping = trapping;
wrongTrapping.reactant_names = {'M_{i}^{+1}@face'};
wrongElectron = metalElectron;
wrongElectron.reactant_names = {'M_{s}^{+1}@sheet'};
unbalanced.reactions = {wrongTrapping, wrongElectron};
checked.interfaces = {unbalanced};
report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD', []);
errors = report.errors(~cellfun(@isempty, strfind(report.errors, 'interfaces')));
for k = 1:numel(errors)
    fprintf('  %s\n', errors{k});
end
siteError = any(~cellfun(@isempty, strfind(errors, 'site M_site does not balance')));
chargeError = any(~cellfun(@isempty, strfind(errors, 'charge does not balance')));
report_check('the unbalanced site and charge are named', double(~(siteError && chargeError)), 0);

fprintf('\n(b) trapped M is conserved\n');
plain = conditions;
plain.interfaces = {face};
result = KROGER.D3RP1D_TD(plain, defects, rxns, [], [], options);
kM = find(strcmp(defects.element_names, 'M'));
totalM = result.element_totals(kM, :);
sheetM = result.interface_states.sheet_element_totals_cm2(kM, end);
fprintf('  M on the interface %.3e cm-2 of %.3e cm-2\n', sheetM, totalM(1));
report_check('M on the interface at the end (above 1e12 cm-2)', double(~(sheetM > 1e12)), 0);
report_check('bulk + sheet M conserved (below 1e-8 relative)', double(~(max(abs(totalM/totalM(1) - 1)) < 1e-8)), 0);

fprintf('\n(c) dipole sheet species\n');
dipolar = conditions;
dipoleFace = face;
dipoleNeutral = neutral;
dipoleNeutral.dipole_separation_nm = 0.5;
dipoleNeutral.dipole_eps_r = 2.0;
dipoleFace.sheet_species = {trapped, dipoleNeutral};
dipoleFace.reactions{1}.kb_mode = 'DetailedBalance';
dipolar.interfaces = {dipoleFace};
resultDipole = KROGER.D3RP1D_TD(dipolar, defects, rxns, [], [], options);
states = resultDipole.interface_states;
step = states.dipole_step_V(end);
% step = q n d/(eps0 eps_r) of the dipole density n (d in cm)
expected = conditions.q*states.sheet_species_density_cm2(2, end)*0.5e-7/(conditions.eps0*2.0);
shift = resultDipole.prof(end).psi(1) - resultDipole.prof(1).psi(1);
fprintf('  dipole step %.4f V (q n d/(eps0 eps_r) %.4f V), contact potential moved %.4f V\n', step, expected, shift);
report_check('the dipole step is q n d/(eps0 eps_r) (below 1e-9 relative)', double(~(abs(step/expected - 1) < 1e-9)), 0);
report_check('the contact potential moves by the dipole step (below 1e-6 V)', double(~(abs(shift - step) < 1e-6)), 0);
lowering = states.barrier_eV(1) - states.barrier_eV(end);
fprintf('  Schottky barrier %.4f eV at the start, %.4f eV at the end\n', states.barrier_eV(1), states.barrier_eV(end));
report_check('the dipole step lowers the Schottky barrier by the step (below 1e-6 eV)', double(~(abs(lowering - step) < 1e-6)), 0);
