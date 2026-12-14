%% Ag_TID_sim_v10_make_problem.m
% Writes version 10 of the Ag_TID_sim problem (Ag_TID_sim_v10_problem.json)
% from version 8 (Ag_TID_sim_v8_problem.json, Ag_TID_sim_v8_make_problem.m)
% with these changes and nothing else (the self-consistent Schottky barrier
% current of README_D3RP.md):
%   - velocity saturation of every carrier (Caughey-Thomas,
%     D3RP_Ga2O3_velocity_saturation.m): electrons v_sat = 1e7 cm/s from
%     Ghosh and Singisetti, J. Appl. Phys. 122, 035702 (2017),
%     doi:10.1063/1.4986174, with beta = 2 (a placeholder: none is
%     published for beta-Ga2O3); holes and STH1 1e6 cm/s, beta = 1
%     (placeholders)
%   - schottky_thermionic_emission_contact = true: the velocities of the band
%     electrons and holes at the Schottky contact are derived from thermionic
%     emission over the image-force lowered barrier (v8: 1e7 and 10 cm/s
%     given by hand; those entries are now NaN)
%   - schottky_tunneling_feedback = true: the electrons that tunnel through
%     the barrier enter the solver at their exit points and their current is
%     part of the total current (v8: the leakage was only post-processed)
%   - series resistance 1 ohm in every stage (v8: 0), on the device
%     area of 1 cm2, so the circuit limits the tunneling current
% Everything else as v8.  Run with Ag_TID_sim_v10_run.m (or
% D3RP_problem_run('Ag_TID_sim_v10_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v10_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v10_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 8
series_resistance_ohm = 1;
device_area_cm2 = 1;

%% problem: v8 with the changes
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v8_problem.json'));
carrier_names = problem.material.carrier_names;
electron = find(strcmp(carrier_names, 'e^{-}'));
hole = find(strcmp(carrier_names, 'h^{+}'));
problem.name = 'Ag_TID_sim_v10';
problem.description = 'Ag_TID_sim_v8 with the self-consistent Schottky contact: velocity saturation (electrons 1e7 cm/s, Ghosh and Singisetti 2017; holes and STH1 1e6 cm/s, placeholders), band-carrier contact velocities derived from thermionic emission over the image-force lowered barrier, tunneling through the barrier fed back into the solver, series resistance 1 ohm on 1 cm2; ion pairs added over the whole 9 um';
[vsat, beta] = D3RP_Ga2O3_velocity_saturation(carrier_names);
problem.material.carrier_vsat_cm_s = vsat;
problem.material.carrier_vsat_beta = beta;
problem.boundary_conditions.schottky_thermionic_emission_contact = true;
problem.boundary_conditions.carrier_surface_velocity_left_cm_s([electron hole]) = NaN;
problem.boundary_conditions.schottky_tunneling_feedback = true;
problem.mesh.device_area_cm2 = device_area_cm2;
for k = 1:numel(problem.stages)
    problem.stages(k).bias_series_resistance_ohm = series_resistance_ohm;
end
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v10_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v10_problem.json'));
