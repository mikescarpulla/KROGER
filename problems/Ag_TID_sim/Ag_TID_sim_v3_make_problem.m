%% Ag_TID_sim_v3_make_problem.m
% Writes version 3 of the Ag_TID_sim problem (Ag_TID_sim_v3_problem.json)
% from version 2 (Ag_TID_sim_v2_problem.json, Ag_TID_sim_v2_make_problem.m)
% with these changes and nothing else:
%   - self-trapping h+ -> STH1 back to its version 1 rate (1e12 s^-1, read
%     from Ag_TID_sim_rxns.json; v2: 1e9 s^-1); the reverse rate still
%     follows from detailed balance
%   - STH1 + e- -> 0 capture cross section 1e-21 cm2 (v1 and v2: 1e-18 cm2)
% It keeps the version 2 STH1 mobility (1e-5 cm2/Vs) and Schottky-contact
% surface recombination velocities (1e7, 10 and 1 cm/s for e-, h+, STH1).
% The defect database is the v1 one (Ag_TID_sim_defects.json); the reaction
% database is written as Ag_TID_sim_v3_rxns.json.  Run with
% Ag_TID_sim_v3_run.m (or D3RP_problem_run('Ag_TID_sim_v3_problem.json')),
% or with pyKROGER (problems/ag_tid_sim/ag_tid_sim_v3_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v3_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 2
sth_capture_sigma_cm2 = 1e-21;

%% reaction database: v2 with the v1 self-trapping rate and the new cross section
version_one = kroger_json_read(fullfile(here, 'Ag_TID_sim_rxns.json'));
source = kroger_json_read(fullfile(here, 'Ag_TID_sim_v2_rxns.json'));
rxns = source.rxns;
self_trapping = find(strcmp(rxns.rxn_category, 'self_trapping'));
polaron_recombination = find(strcmp(rxns.rxn_category, 'polaron_recombination'));
rxns.k0(self_trapping) = version_one.rxns.k0(self_trapping);
rxns.notes{self_trapping} = sprintf('Ag_TID_sim_v3: kf = %g s^-1, the Ag_TID_sim (v1) rate', rxns.k0(self_trapping));
rxns.sigma(polaron_recombination) = sth_capture_sigma_cm2;
rxns.notes{polaron_recombination} = sprintf('Ag_TID_sim_v3: sigma = %g cm2', sth_capture_sigma_cm2);
rxns_save(fullfile(here, 'Ag_TID_sim_v3_rxns.json'), rxns, 'Ag_TID_sim_v3 reaction database (Ag_TID_sim_v3_make_problem.m): Ag_TID_sim_v2_rxns.json with self-trapping back at the v1 rate and STH1 + e- at sigma = 1e-21 cm2');
fprintf('Self-trapping h+ -> STH1: kf = %g s^-1; STH1 + e-: sigma = %g cm2\n', rxns.k0(self_trapping), rxns.sigma(polaron_recombination));

%% problem: v2 with the new reaction file
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v2_problem.json'));
problem.name = 'Ag_TID_sim_v3';
problem.description = 'Ag_TID_sim with STH1 mobility 1e-5 cm2/Vs, Schottky-contact surface recombination velocities 1e7 (e-), 10 (h+) and 1 cm/s (STH1), self-trapping h+ -> STH1 at 1e12 s^-1 and STH1 + e- at sigma = 1e-21 cm2: beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs through the structure), then held at -100 V to t = 1e6 s';
problem.rxns_file = 'Ag_TID_sim_v3_rxns.json';
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v3_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v3_problem.json'));
