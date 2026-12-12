%% Ag_TID_sim_v2_make_problem.m
% Writes version 2 of the Ag_TID_sim problem (Ag_TID_sim_v2_problem.json)
% from version 1 (Ag_TID_sim_problem.json, Ag_TID_sim_make_problem.m) with
% these changes and nothing else:
%   - STH1 mobility 1e-5 cm2/Vs (v1: 0.01 cm2/Vs; its diffusivity follows by
%     the Einstein relation)
%   - surface recombination velocities at the Schottky contact: 1e7 cm/s for
%     e-, 10 cm/s for h+ (unchanged) and 1 cm/s for STH1 (v1: 10, 10, 0)
%   - self-trapping h+ -> STH1 1000 times slower: kf = 1e9 s^-1 (v1: 1e12
%     s^-1); the reverse rate still follows from detailed balance, so it is
%     1000 times slower too
% The defect database is the v1 one (Ag_TID_sim_defects.json); the reaction
% database is the v1 one with the self-trapping rate changed, written as
% Ag_TID_sim_v2_rxns.json.  Run with Ag_TID_sim_v2_run.m (or
% D3RP_problem_run('Ag_TID_sim_v2_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v2_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v2_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 1
sth_mobility_cm2_Vs = 1e-5;
schottky_velocity_cm_s.electron = 1e7;
schottky_velocity_cm_s.sth = 1;
self_trapping_slowdown = 1000;

%% reaction database: v1 with self-trapping 1000 times slower
source = kroger_json_read(fullfile(here, 'Ag_TID_sim_rxns.json'));
rxns = source.rxns;
self_trapping = find(strcmp(rxns.rxn_category, 'self_trapping'));
rxns.k0(self_trapping) = rxns.k0(self_trapping)/self_trapping_slowdown;
rxns.notes{self_trapping} = sprintf('Ag_TID_sim_v2: kf = %g s^-1, %g times slower than Ag_TID_sim', rxns.k0(self_trapping), self_trapping_slowdown);
rxns_save(fullfile(here, 'Ag_TID_sim_v2_rxns.json'), rxns, 'Ag_TID_sim_v2 reaction database (Ag_TID_sim_v2_make_problem.m): Ag_TID_sim_rxns.json with self-trapping 1000 times slower');
fprintf('Self-trapping h+ -> STH1: kf = %g s^-1\n', rxns.k0(self_trapping));

%% problem: v1 with the new mobility, surface velocities and reaction file
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_problem.json'));
carrier_names = problem.material.carrier_names;
electron = find(strcmp(carrier_names, 'e^{-}'));
sth = find(strcmp(carrier_names, 'STH_{1}^{+1}'));
problem.name = 'Ag_TID_sim_v2';
problem.description = 'Ag_TID_sim with STH1 mobility 1e-5 cm2/Vs, Schottky-contact surface recombination velocities 1e7 (e-), 10 (h+) and 1 cm/s (STH1), and self-trapping h+ -> STH1 at 1e9 s^-1: beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs through the structure), then held at -100 V to t = 1e6 s';
problem.rxns_file = 'Ag_TID_sim_v2_rxns.json';
problem.material.carrier_mu300(sth) = sth_mobility_cm2_Vs;
problem.boundary_conditions.carrier_surface_velocity_left_cm_s(electron) = schottky_velocity_cm_s.electron;
problem.boundary_conditions.carrier_surface_velocity_left_cm_s(sth) = schottky_velocity_cm_s.sth;
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v2_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v2_problem.json'));
