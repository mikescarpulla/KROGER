%% E16_DK_radiation_damage.m
% Radiation damage with KROGER.DK: Cd Frenkel pairs (V_Cd^-2 + Cd_i^+2) are
% created in CdTe at 300 K at 1e15 cm^-3 s^-1 for 100 s, then the source
% stops and the damage anneals for 1e4 s.  The crystal is closed (no sinks).
% It starts from the dark equilibrium at 300 K (a quenched, as-grown state,
% DK_init = 'fullquench', relaxes by itself at 300 K in this placeholder
% model, so the damage would be hidden in that relaxation).  Checks:
%   (1) without the source the equilibrium stays put
%   (2) Frenkel pairs conserve composition: Cd and Te totals in the defects
%       do not change (relative to the 1e17 cm^-3 pairs created)
%   (3) charge neutrality holds at every output
%   (4) the source acts: V_Cd rises during the irradiation ...
%   (5) ... and recovers (Frenkel-pair recombination) after it stops
%   (6) the recorded generation rate is the one given
% Placeholders: all reaction parameters (CdTe_kinetic_setup).

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'CdTe'))
addpath(fullfile('..', 'D3RP'))

[conditions, defects, rxns] = CdTe_kinetic_setup(true);
conditions.DK_time = [0 1e4];
conditions.DK_T = 300;
conditions.DK_mu_T = 300;
conditions.DK_mu = [-0.9 0];          % Te-rich ambient [mu_Cd mu_Te] (placeholder), for the initial equilibrium
conditions.DK_slab_thickness = Inf;   % closed crystal
conditions.DK_init = 'equilibrium';
conditions.DK_t_out = [0 logspace(-3, 2, 21) logspace(2.05, 4, 15)];
conditions.DK_equilibrium_flag = 'Off';

%% (1) no source
dark = KROGER.DK(conditions, defects, rxns);
relevant = dark.c(:, 1) > 1;
report_check('(1) no source: max rel. change of the equilibrium', max(max(abs(dark.c(relevant, :)./dark.c(relevant, 1) - 1))), 1e-6);

%% Frenkel pairs for 100 s
conditions.DK_generation = DK_generation_source('Cd Frenkel pairs', {'V_{Cd}^{-2}', 'Cd_{i,Te}^{+2}'}, [1 1], [0 100], [1e15 1e15]);
sol = KROGER.DK(conditions, defects, rxns);
fprintf('%d steps\n', sol.nsteps);
pairs_created = 1e15*100;
element_change = max(abs(sol.element_totals_defects - sol.element_totals_defects(:, 1)), [], 2)/pairs_created;
report_check('(2) Cd, Te totals in the defects: max change / pairs created', max(element_change), 1e-8);
charge = sol.q(:)'*sol.c;
report_check('(3) max |net charge| / (n + p)', max(abs(charge)./(sol.c(1, :) + sol.c(2, :))), 1e-8);
iV = find(strcmp(sol.fam_names, 'V_{Cd}'));
[~, i_end_irradiation] = min(abs(sol.t - 100));
V_start = sol.Cfam(iV, 1);
V_peak = sol.Cfam(iV, i_end_irradiation);
V_end = sol.Cfam(iV, end);
fprintf('V_Cd: %.3e at the start, %.3e after 100 s, %.3e after 1e4 s\n', V_start, V_peak, V_end);
report_check('(4) V_Cd rises during the irradiation (start/peak, must be < 1)', V_start/V_peak, 1);
report_check('(5) V_Cd recovers after it ((end - start)/(peak - start), must be < 1)', (V_end - V_start)/(V_peak - V_start), 1);
inside = sol.t > 0 & sol.t < 100;
report_check('(6) recorded generation rate / 1e15 - 1', max(abs(sol.generation_rates(1, inside)/1e15 - 1)), 1e-12);

