%% E17_DK_illumination.m
% Illumination with KROGER.DK and the trap <-> band optics package (dbt_*.m,
% github.com/mikescarpulla/optical_bands_trap_transitions, on the path):
% CdTe at 300 K, starting from the dark equilibrium, is lit for 100 s by a
% Gaussian source of 1e12 photons cm^-2 s^-1 at 2.0 eV (FWHM 50 meV), then
% the light is switched off for 1e7 s (electron-hole recombination at the
% dark densities is slow).  The light makes electron-hole pairs
% (band-to-band absorption, dbt_rates) and photoionizes two traps
% (V_Cd^-2/-1 and Te_Cd^0/+1: trap -> CB and VB -> trap, with their
% stimulated reverses).  Checks:
%   (1) the band-to-band generation rate used is the one of DK_light_rates
%   (2) a steady state is reached under the light
%   (3) charge neutrality holds at every output
%   (4) the light raises n and p (photoconductivity)
%   (5) after the light is off, the crystal returns to the dark equilibrium
% Placeholders: all reaction and optical parameters (CdTe_kinetic_setup,
% CdTe_dbt_params).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
addpath(fullfile('..', 'D3RP'))
if exist('dbt_rates', 'file') ~= 2
    error('E17 needs the dbt optics package (dbt_*.m) on the path')
end

[conditions, defects, rxns] = CdTe_kinetic_setup(true);
dbt_params = CdTe_dbt_params();
dbt_params.light.gauss_tot_flux = 1e12;
dbt_params.light.gauss_center = 2.0;
conditions.DK_time = [0 1e7];
conditions.DK_T = 300;
conditions.DK_mu_T = 300;
conditions.DK_mu = [-0.9 0];          % Te-rich ambient [mu_Cd mu_Te] (placeholder), for the initial equilibrium
conditions.DK_slab_thickness = Inf;
conditions.DK_init = 'equilibrium';
conditions.DK_equilibrium_flag = 'Off';
conditions.DK_band_to_band = 'On';
conditions.DK_optical_transitions = struct('occupied', {'V_{Cd}^{-2}', 'Te_{Cd}^{0}'}, 'empty', {'V_{Cd}^{-1}', 'Te_{Cd}^{+1}'});
conditions.DK_light_time = [0 100 100 + 1e-6];
conditions.DK_light_intensity = [1 1 0];
conditions.DK_t_out = [0 logspace(-6, 1.9, 32) 100 100 + logspace(-6, log10(1e7 - 100), 40)];

sol = KROGER.DK(conditions, defects, rxns, [], dbt_params);
fprintf('%d steps\n', sol.nsteps);

%% (1) the generation rate
model = kinetic_network(defects, conditions, 300, rxns);
direct = DK_light_rates(model, conditions, 300, dbt_params, conditions.DK_optical_transitions, true);
report_check('(1) G_band_to_band / DK_light_rates - 1', abs(sol.optical.G_band_to_band(1)/direct.G_band_to_band - 1), 1e-12);
fprintf('G = %.3e cm^-3 s^-1; k_TC = %s s^-1, k_VT = %s s^-1\n', direct.G_band_to_band, mat2str(direct.k_TC, 3), mat2str(direct.k_VT, 3));

%% (2) steady state under the light, (4) photoconductivity
ie = find(strcmp(sol.names, 'e^{-}'));
ih = find(strcmp(sol.names, 'h^{+}'));
lit = find(sol.t <= 100);
[~, i_half] = min(abs(sol.t - 50));
report_check('(2) steady state: rel. change of n from t = 50 s to 100 s', abs(sol.c(ie, lit(end))/sol.c(ie, i_half) - 1), 1e-6);
fprintf('dark n = %.3e, p = %.3e; lit n = %.3e, p = %.3e cm^-3\n', sol.c(ie, 1), sol.c(ih, 1), sol.c(ie, lit(end)), sol.c(ih, lit(end)));
report_check('(4) photoconductivity: n(dark)/n(lit) (must be < 1)', sol.c(ie, 1)/sol.c(ie, lit(end)), 1);

%% (3) charge neutrality
report_check('(3) max |net charge| / (n + p)', max(abs(sol.q(:)'*sol.c)./(sol.c(ie, :) + sol.c(ih, :))), 1e-6);

%% (5) back to the dark equilibrium
relevant = sol.c(:, 1) > 1e-2;
report_check('(5) 1e7 s after the light: max |ln(c/c_dark)|', max(abs(log(sol.c(relevant, end)./sol.c(relevant, 1)))), 1e-2);
