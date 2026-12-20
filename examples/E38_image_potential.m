%% E38_image_potential.m
% The image potential of charged species near a Schottky contact
% (conditions.image_potential_flag, D3RP/D3RP_image_potential_shift.m; off by
% default).  A species of charge Z at distance d from the metal has the
% energy E = -Z^2 q/(16 pi eps0 eps_r max(d, d_c)), d_c =
% conditions.image_potential_cutoff_nm (default 0.2 nm), eps_r =
% conditions.schottky_ifl_eps_r for band carriers and conditions.eps_r for
% defects (Sze and Ng, Physics of Semiconductor Devices, 3rd ed., section
% 3.2.4, doi 10.1002/9780470068328).  The energy enters the bands like the
% position-dependent bands of layers (D3RP_band_profile.m), so the trap
% levels of trap-assisted tunneling, Hurkx and Poole-Frenkel follow the
% image shifts of the trap's own charge states.
%   (a) a 0.8 eV Schottky diode (N_D 1e16) with the thermionic contact: the
%       reverse current is thermionic emission over the image-lowered
%       barrier (within 1 % of the formula) and the same as the field-based
%       lowering of the thermionic contact alone
%   (b) no current at zero bias
%   (c) the problem checks: an insulator layer is refused, a cutoff under
%       0.1 nm is warned about
%   (d) the AB wafer at -2 V with a 1 eV barrier, trap-assisted tunneling,
%       Hurkx and Poole-Frenkel on: the run passes its checks; the mobile
%       M_i^+ fill their image well at the metal and the element inventory
%       is kept to a few 1e-6
%   (e) the image-force lowering of the thermionic contact
%       (D3RP_image_force_factor.m) stays finite when the field pushes the
%       electron into the metal: above ~1e8 V/cm the former formula gave a
%       0/0 derivative, which stalled a run with mobile donors piled at a
%       blocking contact
% pyKROGER: tests/test_d3rp_image_potential.py,
% tests/test_d3rp_thermionic_contact.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
phiB = 0.8;
ND = 1e16;
parameters = D3RP_hypothetical_AB_parameters();
parameters.acceptor_total_cm3 = 1e5;
parameters.donor_total_cm3 = 1e5;
parameters.donor_mobility_cm2_Vs = 0;
parameters.right_donor_concentration_cm3 = 1e5;
parameters.electron_mobility_cm2_Vs = 5e4;
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions = rmfield(conditions, 'thickness_um');
conditions.layers = struct('name', 'n', 'thickness_um', 5, 'donor_density_cm3', ND);
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = phiB;
conditions.schottky_thermionic_emission_contact = true;
conditions.schottky_ifl_eps_r = conditions.eps_r;
conditions.carrier_surface_velocity_left_cm_s = [NaN, NaN];
conditions.carrier_vsat_cm_s = [NaN, NaN];
conditions.carrier_vsat_beta = [NaN, NaN];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.steady_state = true;
conditions.mesh_hmax_um = 0.1;
conditions.mesh_h0_nm = 0.1;
withImage = conditions;
withImage.image_potential_flag = 'On';
options.accept_warnings = true;

fprintf('\n(a) reverse current against thermionic emission over the lowered barrier\n');
q = conditions.q;
kT = conditions.kB*300;
eps = conditions.eps_r*conditions.eps0;
Nc = parameters.Nc_cm3;
vR = 120.17*parameters.electron_thermal_mass*300^2/(q*Nc);
Vbi = phiB - kT*log(Nc/ND);
biases = [-2, -0.5];
for k = 1:numel(biases)
    V = biases(k);
    Em = sqrt(2*q*ND*(Vbi - V - kT)/eps);
    lowering = sqrt(q*Em/(4*pi*eps));
    formula = q*Nc*vR*exp(-(phiB - lowering)/kT)*(exp(V/kT) - 1);
    run = conditions;
    run.bias_times_s = 0;
    run.bias_voltages_V = V;
    run.t_out = [1e-9, 1e-6];
    evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
    fieldBased = result.currents.J_total(end);
    run = withImage;
    run.bias_times_s = 0;
    run.bias_voltages_V = V;
    run.t_out = [1e-9, 1e-6];
    evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
    J = result.currents.J_total(end);
    fprintf('  V = %g V: J = %.7e A/cm2 with the image, %.7e field-based, %.7e formula\n', V, J, fieldBased, formula);
    if V == -2
        profile = result.prof(end);
        fprintf('  potential at the contact node %.10e V and at node 41 %.10e V (pyKROGER: the same to round-off)\n', profile.psi(1), profile.psi(41));
    end
    report_check(sprintf('V = %g V: J against the formula (relative)', V), abs(J/formula - 1), 0.01);
    report_check(sprintf('V = %g V: J against the field-based lowering (relative)', V), abs(J/fieldBased - 1), 0.01);
end

fprintf('\n(b) zero bias\n');
run = withImage;
run.bias_times_s = 0;
run.bias_voltages_V = 0;
run.t_out = [1e-9, 1e-6];
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
J0 = result.currents.J_total(end);
run = withImage;
run.bias_times_s = 0;
run.bias_voltages_V = -0.5;
run.t_out = [1e-9, 1e-6];
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
Jreverse = result.currents.J_total(end);
fprintf('  J(0) = %.3e A/cm2, J(-0.5 V) = %.3e A/cm2\n', J0, Jreverse);
report_check('|J(0)|/|J(-0.5 V)|', abs(J0)/abs(Jreverse), 2e-3);

fprintf('\n(c) problem checks\n');
small = withImage;
small.image_potential_cutoff_nm = 0.05;
report = D3RP_problem_check(small, defects, rxns, 'D3RP1D_TD');
report_check('a cutoff of 0.05 nm is warned about', double(~any(~cellfun(@isempty, strfind(report.warnings, 'image_potential_cutoff_nm')))), 0);
insulated = withImage;
insulated.layers = [struct('name', 'oxide', 'thickness_um', 0.01, 'donor_density_cm3', 0, 'insulator_flag', 'On'), struct('name', 'n', 'thickness_um', 5, 'donor_density_cm3', ND, 'insulator_flag', 'Off')];
report = D3RP_problem_check(insulated, defects, rxns, 'D3RP1D_TD');
report_check('an insulator layer is refused', double(~any(~cellfun(@isempty, strfind(report.errors, 'image')))), 0);

fprintf('\n(d) trap-assisted tunneling, Hurkx and Poole-Frenkel with the image potential\n');
parameters = D3RP_hypothetical_AB_parameters();
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = 1.0;
conditions.schottky_tunneling_mass = 0.3;
conditions.schottky_ifl_eps_r = 10;
conditions.schottky_richardson_A_cm2K2 = 41;
conditions.mesh_h0_nm = 0.2;
conditions.solver.rtol = 0.02;
conditions.schottky_trap_tunneling_reactions = {rxns.rxn_names{1}, rxns.rxn_names{3}};
conditions.trap_field_enhancement_reactions = {rxns.rxn_names{1}, rxns.rxn_names{3}};
conditions.trap_poole_frenkel_reactions = {rxns.rxn_names{3}};
conditions.image_potential_flag = 'On';
conditions.bias_times_s = [0, 1e-9, 1e-6];
conditions.bias_voltages_V = [0, -2, -2];
conditions.t_out = [1e-9, 1e-7, 1e-6];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
evalc('result = KROGER.D3RP1D_TD(conditions, defects, rxns, [], [], options);');
fprintf('  end currents: J_total %.10e, J_trap_tunneling %.10e A/cm2\n', result.currents.J_total(end), result.currents.J_trap_tunneling(end));
checkNames = {result.checks.name};
passing = {'Poisson residual', 'charge conservation', 'current continuity'};
for k = 1:numel(passing)
    row = result.checks(strcmp(checkNames, passing{k}));
    report_check(sprintf('%s passes', passing{k}), double(~strcmp(row.status, 'pass')), 0);
end
row = result.checks(strcmp(checkNames, 'element conservation'));
report_check('element conservation', row.value, 1e-5);

fprintf('\n(e) image-force lowering when the field pushes the electron into the metal\n');
bc = struct();
bc.image_force_charge = [-1; 0];
bc.image_force_coefficient_eV = 0.0012;
kT = 0.025852;
h = 1e-7;
scale = bc.image_force_coefficient_eV/kT;
innerPhi = [-1e5, -1e3, -10];
for k = 1:numel(innerPhi)
    [factor, dlnInner, dlnSurface] = D3RP_image_force_factor(bc, 0, innerPhi(k), h, kT);
    field = kT*innerPhi(k)/h;
    report_check(sprintf('finite at %.1e V/cm', field), double(~all(isfinite([factor; dlnInner; dlnSurface]))), 0);
    report_check(sprintf('ln(factor) = scale/(2 sqrt|F|) at %.1e V/cm (rel.)', field), abs(log(factor(1))/(scale/(2*sqrt(-field))) - 1), 1e-6);
    report_check(sprintf('its derivative at %.1e V/cm (rel.)', field), abs(dlnInner(1)/(scale/(4*(-field)^1.5)*kT/h) - 1), 1e-6);
end
% pyKROGER (tests/test_d3rp_thermionic_contact.py) gives at -2.6e8 V/cm
[factor, dlnInner] = D3RP_image_force_factor(bc, 0, -1e3, h, kT);
report_check('the factor is that of pyKROGER', abs(factor(1) - 1.0000014434785776), 1e-15);
report_check('its derivative is that of pyKROGER (rel.)', abs(dlnInner(1)/7.217387678510747e-10 - 1), 1e-13);
