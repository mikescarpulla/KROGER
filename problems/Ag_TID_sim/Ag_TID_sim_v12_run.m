%% Ag_TID_sim_v12_run.m
% Runs version 12 of the Ag_TID_sim problem (Ag_TID_sim_v12_problem.json):
% Ag_TID_sim_v11 with Frenkel pairs made by the beam and the Ga
% interstitials that reach the Schottky contact turned into interface states
% (ag_tid_sim_v12_make_problem.py in pyKROGER writes the files).  Set
% problem_version = 'v13' to run version 13 (Ga interstitials turned into interface
% dipoles; problem_version = 'v13' set before running).  pyKROGER runs the same files
% (problems/ag_tid_sim/ag_tid_sim_v12_run.py).  Saves each stage as
% Ag_TID_sim_<version>_stage<k>.mat and prints the leakage current at the
% Schottky face, the Ga interstitials in the wafer, the interface densities,
% the dipole step and the Ga balance (Ga_i - V_Ga in the bulk plus the Ga
% held at the interface, cm^-2).
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clearvars -except problem_version
clc

if ~exist('problem_version', 'var')
    problem_version = 'v12';
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

problem_file = fullfile(here, ['Ag_TID_sim_', problem_version, '_problem.json']);
options.accept_warnings = true;
[results, stage_conditions, defects, rxns] = D3RP_problem_run(problem_file, '', fullfile(here, ['Ag_TID_sim_', problem_version]), options);

gallium = find(strcmp(defects.element_names, 'Ga'));
interstitial = find(strcmp(results{1}.names, 'Ga_{i}^{+3}'));
shutter = results{end}.stage_start_s;
fprintf('\n%5s %24s %19s %13s %14s %11s %17s\n', 'stage', 't from shutter close (s)', 'J Schottky (A/cm2)', 'Ga_i (cm^-2)', 'sheet (cm^-2)', 'dipole (V)', 'Ga total (cm^-2)');
for s = 1:numel(results)
    result = results{s};
    for k = 1:numel(result.t)
        if s < numel(results) && k ~= numel(result.t)
            continue
        end
        if s == numel(results) && result.t(k) < 1 && mod(k - 1, 6) ~= 0
            continue
        end
        P = result.prof(k);
        schottky_face = P.J_total(1);
        areal = trapz(P.x_um*1e-4, P.C(:, interstitial));
        sheet = 0;
        dipole = 0;
        if isfield(result, 'interface_states') && isfield(result.interface_states, 'sheet_species_density_cm2')
            sheet = sum(result.interface_states.sheet_species_density_cm2(:, k));
            dipole = result.interface_states.dipole_step_V(k);
        end
        total = result.element_totals(gallium, k);
        fprintf('%5d %24.4e %19.4e %13.4e %14.4e %11.4e %17.4e\n', s, result.stage_start_s + result.t(k) - shutter, schottky_face, areal, sheet, dipole, total);
    end
end
