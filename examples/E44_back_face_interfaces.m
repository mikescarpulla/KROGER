%% E44_back_face_interfaces.m
% Interface states and dipoles at the back face (the right face of a full
% wafer): conditions.interface_defects and conditions.interfaces entries at
% 'right' (D3RP/D3RP_interface_states_build.m,
% D3RP_interface_reactions_build.m).  A dipole there steps the potential of
% the right contact, the surface densities follow it, and the states there
% exchange electrons with the metal of the right contact, whose Fermi level
% moves with the device voltage.  The dipole sign is the same at both faces:
% dipole_separation_nm > 0 puts the positive ends toward +x.
% The check is a mirror image:
%   (a) the AB p (1 um, 1e17) / n (2 um, 1e16) diode with a Schottky contact
%       (1.0 eV) on the p side at the front, amphoteric states that exchange
%       electrons, holes and electrons of the metal there, and a dipole
%       sheet (5e12 cm^-2, 0.3 nm), at -0.5 V
%   (b) the same diode turned round: n / p with the Schottky contact, the
%       states and the dipole (-0.3 nm, so the positive ends still face the
%       semiconductor) at the back face, at +0.5 V
% (b) must be (a) read from the other end: the potential, the state
% densities, the dipole step and the current (with its sign turned).
% pyKROGER: tests/test_d3rp_back_face_interfaces.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
parameters.acceptor_total_cm3 = 1e5;
parameters.donor_total_cm3 = 1e5;
parameters.donor_mobility_cm2_Vs = 0;
parameters.right_donor_concentration_cm3 = 1e5;
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions = rmfield(conditions, 'thickness_um');
conditions.carrier_vsat_cm_s = [NaN, NaN];
conditions.carrier_vsat_beta = [NaN, NaN];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.mesh_hmax_um = 0.05;
conditions.bias_times_s = [0, 1e-9, 1e-6];
conditions.t_out = [1e-9, 1e-7, 1e-6];
options.accept_warnings = true;
voltage = -0.5;
dipoleCount = 5e12;
dipoleLength = 0.3;

states = struct();
states.name = 'face states';
states.kind = 'amphoteric';
states.density_per_eV_cm2 = 1e12;
states.U_eV = 0.2;
states.neutral_level_below_Ec_eV = 1.0;
states.width_eV = 1.0;
states.bins = 4;
states.capture_carriers = {'e^{-}', 'h^{+}'};
states.capture_cross_section_cm2 = [1e-15, 1e-15];
states.metal_exchange_rate_s = 1e3;
dipoles = struct();
dipoles.name = 'face dipoles';
dipoles.sites = struct('name', 'dipole sites', 'density_cm2', dipoleCount);
dipole = struct('name', 'dipole', 'charge', 0, 'site', 'dipole sites', 'initial_cm2', dipoleCount, 'dipole_separation_nm', dipoleLength, 'dipole_eps_r', 5);

results = cell(1, 2);
for k = 1:2
    device = conditions;
    if k == 1
        fprintf('\n(a) states and dipole at the front contact, %.1f V\n', voltage);
        device.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {1e17, 0}, 'donor_density_cm3', {0, 1e16});
        device.EFs_ref = {'Ec', 'bulk'};
        device.EFs_left_eV = 1.0;
        location = 'left';
        dipole.dipole_separation_nm = dipoleLength;
        device.bias_voltages_V = [0, voltage, voltage];
    else
        fprintf('\n(b) the mirror image: states and dipole at the back face, %.1f V\n', -voltage);
        device.layers = struct('name', {'n', 'p'}, 'thickness_um', {2, 1}, 'acceptor_density_cm3', {0, 1e17}, 'donor_density_cm3', {1e16, 0});
        device.EFs_ref = {'bulk', 'Ec'};
        device.EFs_right_eV = 1.0;
        location = 'right';
        dipole.dipole_separation_nm = -dipoleLength;
        device.bias_voltages_V = [0, -voltage, -voltage];
    end
    states.location = location;
    dipoles.location = location;
    dipoles.sheet_species = {dipole};
    device.interface_defects = {states};
    device.interfaces = {dipoles};
    evalc('results{k} = KROGER.D3RP1D_TD(device, defects, rxns, [], [], options);');
    status = {results{k}.checks.status};
    report_check('every post-run check passes', double(any(strcmp(status, 'fail'))), 0);
end
front = results{1};
back = results{2};

fprintf('\n(c) the back face is the mirror image of the front\n');
xFront = front.prof(end).x_um(:);
xBack = back.prof(end).x_um(:);
report_check('the meshes are mirror images (um)', max(abs(xFront - (xBack(end) - flipud(xBack)))), 1e-12);
worst = 0;
for k = 1:numel(front.prof)
    psiFront = front.prof(k).psi(:);
    psiBack = flipud(back.prof(k).psi(:));
    worst = max(worst, max(abs((psiFront - psiFront(end)) - (psiBack - psiBack(end)))));
end
report_check('the potentials are mirror images (kBT)', worst, 1e-8);
report_check('the state densities are the same (cm^-2)', max(abs(front.interface_states.density_cm2(:) - back.interface_states.density_cm2(:))), 1.0);
stepFront = front.interface_states.dipole_step_V(:);
stepBack = back.interface_states.dipole_step_right_V(:);
fprintf('  dipole step: front %.8f V, back face %.8f V\n', stepFront(end), stepBack(end));
report_check('the dipole steps are equal and opposite (rel.)', max(abs(stepFront + stepBack))/abs(stepFront(end)), 1e-12);
fprintf('  current: front %.6e A/cm2, back face %.6e A/cm2\n', front.currents.J_total(end), back.currents.J_total(end));
report_check('the currents are equal and opposite (rel.)', abs(back.currents.J_total(end) + front.currents.J_total(end))/abs(front.currents.J_total(end)), 1e-3);

fprintf('\n(d) MATLAB = Python\n');
% pyKROGER (tests/test_d3rp_back_face_interfaces.py) gives these for (b)
python_psi_right = 0.4352325354476103;
python_state_4 = 181004002175.29758;
fprintf('  psi at the back face %.16g, state 4 %.17g cm^-2\n', back.prof(end).psi(end), back.interface_states.density_cm2(4, end));
report_check('psi at the back face is that of pyKROGER', abs(back.prof(end).psi(end) - python_psi_right), 1e-9);
report_check('the fourth state density is that of pyKROGER (rel.)', abs(back.interface_states.density_cm2(4, end) - python_state_4)/python_state_4, 1e-6);
