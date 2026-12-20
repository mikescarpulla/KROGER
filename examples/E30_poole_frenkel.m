%% E30_poole_frenkel.m
% Poole-Frenkel lowering of the emission from chosen traps
% (conditions.trap_poole_frenkel_reactions, D3RP/D3RP_field_enhancement_*.m;
% off by default).  The emission of a trap whose empty state attracts the
% carrier (a Coulomb well, here M_i^{+1} + e -> M_i^{0}) is raised by
% exp(dE/kT), dE = sqrt(q|F|/(pi eps0 eps_r)), at most the depth of the
% level.  The AB wafer with a 1 eV Schottky barrier at -2 V:
%   (a) the lowering constant: dE at 1 MV/cm and eps_r 10 (0.24 eV)
%   (b) the factors at the nodes against the formula
%   (c) with the lowering less M_i^{0} is left in the depletion layer near
%       the contact, and the end values for pyKROGER
%       (tests/test_d3rp_poole_frenkel.py)
%   (d) the Hurkx factor (D3RP_hurkx_gamma.m) rises smoothly through 1 V/cm
%       (the field enters as F_eff = F^2/sqrt(F^2 + (1 V/cm)^2), as it does
%       in dE here), its field derivative, and its values for pyKROGER
% pyKROGER: tests/test_d3rp_poole_frenkel.py, tests/test_d3rp_trap_tunneling.py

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
conditions.bias_times_s = [0, 1e-9, 1e-6];
conditions.bias_voltages_V = [0, -2, -2];
conditions.t_out = [1e-9, 1e-7, 1e-6];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
options.accept_warnings = true;

fprintf('\n(a) the lowering constant\n');
lowered = conditions;
lowered.trap_poole_frenkel_reactions = {rxns.rxn_names{3}};
model = kinetic_network(defects, lowered, lowered.T_anneal, rxns);
setup = D3RP_field_enhancement_setup(model, lowered);
si = D3RP_si_constants();
expected = sqrt(si.elementary_charge_C*1e8/(pi*si.vacuum_permittivity_F_m*10));
fprintf('  dE at 1 MV/cm: %.6f eV\n', setup.poole_frenkel_beta*1e3);
report_check('beta sqrt(1e6 V/cm) is sqrt(qF/(pi eps0 eps_r)) (relative, below 1e-12)', double(~(abs(setup.poole_frenkel_beta*1e3 - expected)/expected < 1e-12)), 0);
report_check('it is about 0.24 eV', double(~(abs(expected - 0.24) < 0.005)), 0);

fprintf('\n(b) the factors against the formula\n');
kT = lowered.kB*lowered.T_anneal;
x = [0, 0.5e-7, 1.2e-7, 2e-7, 3.5e-7, 6e-7, 1e-6, 3e-6, linspace(1e-5, 1e-3, 6)];
phi = linspace(0, -60, numel(x));
[forward, ~, ~, ~, ~, backward] = D3RP_field_enhancement_factor(setup, phi, x, lowered);
left = max((1:numel(x)) - 1, 1);
right = min((1:numel(x)) + 1, numel(x));
field = abs(-kT*(phi(right) - phi(left))./(x(right) - x(left)));
% the field enters as F_eff = F^2/sqrt(F^2 + (1 V/cm)^2) (D3RP_smooth_field.m)
effective = field.^2./sqrt(field.^2 + 1);
formula = exp(min(setup.poole_frenkel_beta*sqrt(effective), setup.depth_eV(1))/kT);
report_check('capture unchanged', max(abs(forward - 1)), 0);
report_check('emission factor exp(dE/kT) (relative, below 1e-13)', double(~(max(abs(backward - formula)./formula) < 1e-13)), 0);

fprintf('\n(c) reverse bias: the lowering empties M_i^{0} near the contact\n');
plain = KROGER.D3RP1D_TD(conditions, defects, rxns, [], [], options);
result = KROGER.D3RP1D_TD(lowered, defects, rxns, [], [], options);
k = find(strcmp(result.names, 'M_{i}^{0}'), 1);
near = result.prof(end).x_um < 0.05;
plainFilled = sum(plain.prof(end).C(near, k));
loweredFilled = sum(result.prof(end).C(near, k));
fprintf('  M_i^0 summed over the nodes within 50 nm: %.12e without, %.12e with the lowering\n', plainFilled, loweredFilled);
fprintf('  end J_total %.12e A/cm2\n', result.currents.J_total(end));
report_check('less M_i^0 near the contact with the lowering', double(~(loweredFilled < plainFilled)), 0);
status = {result.checks.status};
checkNames = {result.checks.name};
for name = {'Poisson residual', 'charge conservation', 'element conservation', 'current continuity'}
    report_check(sprintf('check %s passes', name{1}), double(~(strcmp(status{strcmp(checkNames, name{1})}, 'pass'))), 0);
end
fprintf('\n(d) the Hurkx factor near zero field and its quadrature\n');
% the field enters as F_eff = F^2/sqrt(F^2 + (1 V/cm)^2): Gamma rises smoothly
% through 1 V/cm (a hard cut there made the rates jump by ~3e-4)
fields = linspace(0.9, 1.1, 21);
[gammaNear, dgammaNear] = D3RP_hurkx_gamma(0.8, fields, 0.3, 0.025852);
steps = diff(gammaNear);
report_check('Gamma rises smoothly through 1 V/cm (largest/smallest step - 1)', max(steps)/min(steps) - 1, 0.1);
step = 1e-6;
up = D3RP_hurkx_gamma(0.8, fields + step, 0.3, 0.025852);
down = D3RP_hurkx_gamma(0.8, fields - step, 0.3, 0.025852);
report_check('dGamma/dF = central differences (relative)', max(abs(dgammaNear - (up - down)/(2*step))./abs(dgammaNear)), 1e-6);
% pyKROGER (tests/test_d3rp_trap_tunneling.py) gives these
[gamma, dgamma] = D3RP_hurkx_gamma(0.8, [0.5, 1.0001, 1e3, 1e6], 0.3, 0.025852);
pythonGamma = [0.00011501089289175978, 0.00024783227615079626, 0.03194198397048847, 6728.147435452415];
pythonDgamma = [0.0002760493327907027, 0.000247844095006275, 2.1788097474540106e-05, 0.08609294350759553];
report_check('Gamma is that of pyKROGER (relative)', max(abs(gamma - pythonGamma)./pythonGamma), 1e-13);
report_check('dGamma/dF is that of pyKROGER (relative)', max(abs(dgamma - pythonDgamma)./pythonDgamma), 1e-13);
