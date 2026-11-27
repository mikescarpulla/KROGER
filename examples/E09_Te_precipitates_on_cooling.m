%% E09_Te_precipitates_on_cooling.m
% CdTe equilibrated at 1173 K under Te-rich ambient and cooled at 1 K/s
% to 300 K.  Te interstitials can leave to the surfaces (sinks, slab of
% thickness L) or form Te precipitates (homogeneous nucleation).
% Precipitation only matters when the surfaces are too far:
%   L = 2 um: Te_i reach the surfaces; no precipitates form
%   L = 2 mm: Te_i are trapped; supersaturation; clusters nucleate
% A third run (2 mm, precipitation switched off) shows the Te_i that
% would be quenched in without clusters.

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
[conditions, defects, rxns, precips] = CdTe_kinetic_setup(false);
conditions.kSQ_mu_T = 300;
conditions.kSQ_mu = [-0.9 0];             % Te-rich ambient [mu_Cd mu_Te] (placeholder)
label = {'L = 2 um, precipitation on', 'L = 2 mm, precipitation on', 'L = 2 mm, precipitation off'};
L_cm = [2e-4 0.2 0.2];
with_precips = [true true false];
Te_i_end = zeros(1, 3);
precips_units_end = zeros(1, 3);
for ic = 1:3
    c = conditions;
    c.kSQ_time = [0 873];
    c.kSQ_T = [1173 300];
    c.kSQ_slab_thickness = L_cm(ic);
    c.kSQ_t_out = linspace(0, 873, 98);
    c.kSQ_equilibrium_flag = 'On';
    tic;
    if with_precips(ic)
        s = kinetic_SQ(c, defects, rxns, precips);
    else
        s = kinetic_SQ(c, defects, rxns, []);
    end
    iTi = find(strcmp(s.fam_names, 'Te_{I,split}'));
    iVC = find(strcmp(s.fam_names, 'V_{Cd}'));
    Te_i_end(ic) = s.Cfam(iTi, end);
    fprintf('\n%s: %.1f s, %d steps, %d rejected\n', label{ic}, toc, s.nsteps, s.nrejected);
    fprintf('   at 300 K: Te_i %.3e, V_Cd %.3e, p %.3e cm^-3\n', s.Cfam(iTi, end), s.Cfam(iVC, end), s.c(find(strcmp(s.names, 'h^{+}')), end));
    if with_precips(ic)
        fprintf('   precipitates %.3e cm^-3, mean radius %.2f nm, Te in precipitates %.3e cm^-3\n', s.precips_number(end), s.precips_mean_radius_nm(end), s.precips_units(end));
        precips_units_end(ic) = s.precips_units(end);
    end
    iTeq = strncmp(s.names, 'Te_{I', 5);
    ce = sum(s.c_equilibrium(iTeq, :), 1);
    kd = find(s.Cfam(iTi, :) > 2*ce, 1);
    if ~isempty(kd)
        fprintf('   Te_i exceed twice their equilibrium value below T = %.0f K\n', s.T(kd));
    end
end
fprintf('\n');
report_check('2 um film: Te in precipitates / Te_i quenched in a 2 mm wafer', precips_units_end(1)/Te_i_end(3), 1e-3);
report_check('2 mm wafer: Te_i(with precipitate)/Te_i(without) must be < 0.99', Te_i_end(2)/Te_i_end(3), 0.99);

