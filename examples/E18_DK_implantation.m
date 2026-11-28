%% E18_DK_implantation.m
% Ion implantation with KROGER.DK: Te atoms are implanted into a closed CdTe
% crystal at 900 K (in equilibrium with a Te-rich ambient at the start) as
% neutral Te interstitials, 1e14 cm^-3 s^-1 for 1000 s (1e17 cm^-3), with
% 1e12 cm^-3 seed Te precipitates of ~1000 atoms.  The implanted Te
% supersaturates the crystal and goes into the precipitates; the run goes on
% for 1e4 s after the implant.  Checks:
%   (1) Te accounting: Te in defects + precipitates rises by exactly the
%       implanted dose
%   (2) Cd is unchanged
%   (3) charge neutrality holds at every output
%   (4) most of the implanted Te ends up in the precipitates
% Placeholders: all reaction and precipitate parameters (CdTe_kinetic_setup).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
addpath(fullfile('..', 'D3RP'))

[conditions, defects, rxns, precips] = CdTe_kinetic_setup(true);
conditions.DK_time = [0 1.1e4];
conditions.DK_T = 900;
conditions.DK_mu_T = 900;
conditions.DK_mu = [-0.9 0];          % Te-rich ambient [mu_Cd mu_Te] (placeholder), for the initial equilibrium
conditions.DK_slab_thickness = Inf;   % closed crystal: only the implant adds Te
conditions.DK_init = 'equilibrium';
conditions.DK_equilibrium_flag = 'Off';
conditions.DK_t_out = [0 logspace(-2, 3, 26) 1000 + logspace(0, 4, 13)];

%% seeds
model = kinetic_network(defects, conditions, 900, rxns);
cells = precips_setup(precips, model, defects);
seed = zeros(cells.nz, 1);
seed(find(cells.cell_a <= 1000 & cells.cell_b >= 1000, 1)) = 1e12;
conditions.DK_init_precips = seed;

%% the implant
dose = 1e17;
implant_rate = dose/1000;
conditions.DK_generation = DK_generation_source('Te implant', {'Te_{I,split}^{0}'}, 1, [0 1000], [implant_rate implant_rate]);

sol = KROGER.DK(conditions, defects, rxns, precips);
fprintf('%d steps\n', sol.nsteps);
iTe = find(strcmp(sol.element_names, 'Te'));
iCd = find(strcmp(sol.element_names, 'Cd'));
Te_total = sol.element_totals_defects(iTe, :) + sol.element_totals_precips(iTe, :);
Cd_total = sol.element_totals_defects(iCd, :) + sol.element_totals_precips(iCd, :);
report_check('(1) Te added / dose - 1', abs((Te_total(end) - Te_total(1))/dose - 1), 1e-6);
report_check('(2) Cd change / dose', max(abs(Cd_total - Cd_total(1)))/dose, 1e-8);
ie = find(strcmp(sol.names, 'e^{-}'));
ih = find(strcmp(sol.names, 'h^{+}'));
report_check('(3) max |net charge| / (n + p)', max(abs(sol.q(:)'*sol.c)./(sol.c(ie, :) + sol.c(ih, :))), 1e-6);
in_precipitates = sol.element_totals_precips(iTe, end) - sol.element_totals_precips(iTe, 1);
fprintf('Te in precipitates: %.3e -> %.3e cm^-3; precipitates %.3e cm^-3, mean radius %.2f nm\n', sol.element_totals_precips(iTe, 1), sol.element_totals_precips(iTe, end), sol.precips_number(end), sol.precips_mean_radius_nm(end));
report_check('(4) implanted Te not in precipitates (fraction)', 1 - in_precipitates/dose, 0.1);
