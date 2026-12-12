%% Ag_TID_sim_v6_make_problem.m
% Writes version 6 of the Ag_TID_sim problem (Ag_TID_sim_v6_problem.json)
% from version 5 (Ag_TID_sim_v5_problem.json, Ag_TID_sim_v5_make_problem.m)
% with these changes and nothing else:
%   - STH1 immobile: mobility 0 (v2-v5: 1e-5 cm2/Vs; no hopping diffusivity)
%   - STH1 surface recombination velocity at the Schottky contact 0 (v2-v5:
%     1 cm/s; an immobile carrier has no surface flux anyway)
% Everything else is v5: Schottky-contact velocities 1e7 (e-) and 0.1 cm/s
% (h+), self-trapping 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2, no midgap
% defect, and the v3 databases (Ag_TID_sim_defects.json,
% Ag_TID_sim_v3_rxns.json).  Run with Ag_TID_sim_v6_run.m (or
% D3RP_problem_run('Ag_TID_sim_v6_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v6_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v6_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 5
sth_mobility_cm2_Vs = 0;
schottky_sth_velocity_cm_s = 0;

%% problem: v5 with an immobile STH1
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v5_problem.json'));
sth = find(strcmp(problem.material.carrier_names, 'STH_{1}^{+1}'));
problem.name = 'Ag_TID_sim_v6';
problem.description = 'Ag_TID_sim_v5 with immobile STH1 (mobility 0) and no STH1 exit at the Schottky contact: Schottky-contact velocities 1e7 (e-), 0.1 (h+) and 0 cm/s (STH1), self-trapping at 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2; beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs through the structure), then held at -100 V to t = 1e6 s';
problem.material.carrier_mu300(sth) = sth_mobility_cm2_Vs;
problem.boundary_conditions.carrier_surface_velocity_left_cm_s(sth) = schottky_sth_velocity_cm_s;
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v6_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v6_problem.json'));
