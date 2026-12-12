%% Ag_TID_sim_v5_make_problem.m
% Writes version 5 of the Ag_TID_sim problem (Ag_TID_sim_v5_problem.json)
% from version 3 (Ag_TID_sim_v3_problem.json, Ag_TID_sim_v3_make_problem.m)
% with one change: the surface recombination velocity of band holes at the
% Schottky contact is 0.1 cm/s (v1-v4: 10 cm/s).  Everything else is v3:
% STH1 mobility 1e-5 cm2/Vs, Schottky-contact velocities 1e7 (e-) and 1 cm/s
% (STH1), self-trapping 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2, no midgap
% defect, and the v3 databases (Ag_TID_sim_defects.json,
% Ag_TID_sim_v3_rxns.json).  Run with Ag_TID_sim_v5_run.m (or
% D3RP_problem_run('Ag_TID_sim_v5_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v5_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v5_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the change from version 3
schottky_hole_velocity_cm_s = 0.1;

%% problem: v3 with the new hole velocity
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v3_problem.json'));
hole = find(strcmp(problem.material.carrier_names, 'h^{+}'));
problem.name = 'Ag_TID_sim_v5';
problem.description = 'Ag_TID_sim_v3 with the band-hole surface recombination velocity at the Schottky contact at 0.1 cm/s: STH1 mobility 1e-5 cm2/Vs, Schottky-contact velocities 1e7 (e-), 0.1 (h+) and 1 cm/s (STH1), self-trapping at 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2; beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs through the structure), then held at -100 V to t = 1e6 s';
problem.boundary_conditions.carrier_surface_velocity_left_cm_s(hole) = schottky_hole_velocity_cm_s;
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v5_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v5_problem.json'));
