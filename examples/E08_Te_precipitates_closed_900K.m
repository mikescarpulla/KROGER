%% E08_Te_precipitates_closed_900K.m
% Te precipitation in a closed CdTe crystal (no surfaces, L = Inf):
% equilibrium at 1173 K under Te-rich ambient, quenched to 900 K in 1 us
% and held 1e5 s, with 1e12 cm^-3 seed precipitates of ~1000 atoms.
% Expected:
%   Te (defects + precipitates) is conserved,
%   Te_i drops to the solubility at 900 K raised by the Gibbs-Thomson
%   factor exp((2/3)*gamma*A1*<N>^(-1/3)/kT) of the mean precipitate,
%   the precipitates coarsen (Ostwald ripening: their number falls).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(false);
conditions.kSQ_mu_T = 300;
conditions.kSQ_mu = [-0.9 0];             % Te-rich ambient [mu_Cd mu_Te] (placeholder)
m0 = kinetic_network(defects, conditions, 1173, rxns);
eq0 = kinetic_equilibrium(m0, conditions, 1173, conditions.kSQ_mu, zeros(1, 0), zeros(1, 0));
precips_cells0 = precips_setup(precips, m0, defects);
seed = zeros(precips_cells0.nz, 1);
k = find(precips_cells0.cell_a <= 1000 & precips_cells0.cell_b >= 1000);
seed(k) = 1e12;
conditions.kSQ_init = 'user';
conditions.kSQ_init_c = eq0.c;
conditions.kSQ_init_precips = seed;
conditions.kSQ_time = [0 1e-6 1e5];
conditions.kSQ_T = [1173 900 900];
conditions.kSQ_slab_thickness = Inf;
conditions.kSQ_t_out = [0 logspace(-6, 5, 45)];
conditions.kSQ_dT_max = 20;
conditions.kSQ_verbose = 0;
tic;
s = kinetic_SQ(conditions, defects, rxns, precips);
fprintf('closed 900 K hold with seeds: %.1f s, %d steps, %d rejected\n', toc, s.nsteps, s.nrejected);
iTe = find(strcmp(s.element_names, 'Te'));
Te_tot = s.element_totals_defects(iTe, :) + s.element_totals_precips(iTe, :);
report_check('Te (defects + precipitates): max rel. change', max(abs(Te_tot - Te_tot(1)))/abs(Te_tot(1)), 1e-7);

iTi = find(strcmp(s.fam_names, 'Te_{I,split}'));
Teq = sum(s.c_equilibrium(strncmp(s.names, 'Te_{I', 5), end));
m9 = kinetic_network(defects, conditions, 900, rxns);
precips_data_900K = precips_at_T(precips_cells0, precips, m9, conditions, 900);
kT = conditions.kB*900;
Nm = s.precips_mean_size(end);
GT = exp((2/3)*precips_data_900K.A1g*Nm^(-1/3)/kT);
fprintf('Te_i: start %.3e, end %.3e cm^-3; solubility (flat interface) %.3e, x Gibbs-Thomson at <N> = %.3g: %.3e\n', s.Cfam(iTi, 1), s.Cfam(iTi, end), Teq, Nm, Teq*GT);
report_check('|ln(Te_i / (solubility x Gibbs-Thomson))|', abs(log(s.Cfam(iTi, end)/(Teq*GT))), 0.1);
fprintf('precipitates: %.3e -> %.3e cm^-3, mean radius %.2f nm at 1e5 s\n', s.precips_number(2), s.precips_number(end), s.precips_mean_radius_nm(end));
report_check('ripening: N(end)/N(start) (must be < 0.1)', s.precips_number(end)/s.precips_number(2), 0.1);
for k = [1 10 20 30 40 46]
    fprintf('   t %.2e s: Te_i %.3e  N_precips %.3e  <N> %.3e  EF %.3f eV\n', s.t(k), s.Cfam(iTi, k), s.precips_number(k), s.precips_mean_size(k), s.EF(k));
end
