%% Ag_TID_sim_v7_make_problem.m
% Writes version 7 of the Ag_TID_sim problem (Ag_TID_sim_v7_problem.json)
% from version 6 (Ag_TID_sim_v6_problem.json, Ag_TID_sim_v6_make_problem.m)
% with these changes and nothing else:
%   - STH1 level 0.69 eV above Ev (v1-v6: 0.4 eV): STH1 detrap (and so hop
%     toward the contact by detrapping and drift of the freed hole) about
%     6e4 times more slowly
%   - band-hole surface recombination velocity at the Schottky contact
%     10 cm/s (v5, v6: 0.1 cm/s)
%   - the ion's electron-hole pairs are added from 10 nm below the contact
%     to the back (v1-v6: from the contact; v7 first version, December 13
%     2026: from 1 um), so that the pairs reach through the whole
%     depletion layer without a very high current at the contact
%   - Schottky reverse leakage is computed for every output
%     (D3RP_schottky_leakage_result.m: tunneling mass 0.3 m0, eps_r 10 for
%     image-force lowering, A* = 36 A/cm2/K2)
%   - mesh: first cells 0.1 nm at the contacts (v1-v6: 1 nm), to resolve the
%     barrier
%   - stage 2 output times: also every 30 s to 1 h after the strike
% With the pairs from 1 um (first version) the leakage rose to a peak about
% 16 min after the strike and fell over the next ~10 min: the trapped holes left in the depletion layer hop
% slowly toward the contact and raise the field at the interface as they
% approached; once they landed in the ~0.4 nm layer at the interface their
% field was confined next to the metal and the leakage fell back.
% The databases are the v3 ones (Ag_TID_sim_defects.json,
% Ag_TID_sim_v3_rxns.json).  Run with Ag_TID_sim_v7_run.m (or
% D3RP_problem_run('Ag_TID_sim_v7_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v7_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v7_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 6
sth_level_eV = 0.69;
schottky_hole_velocity_cm_s = 10;
pairs_from_um = 0.01;
tunneling_mass = 0.3;
image_force_eps_r = 10;
richardson_A_cm2K2 = 36;
contact_cell_nm = 0.1;
extra_output_times_s = 30:30:3600;

%% problem: v6 with the changes
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v6_problem.json'));
carrier_names = problem.material.carrier_names;
hole = find(strcmp(carrier_names, 'h^{+}'));
sth = find(strcmp(carrier_names, 'STH_{1}^{+1}'));
problem.name = 'Ag_TID_sim_v7';
problem.description = 'Ag_TID_sim_v6 with the STH1 level 0.69 eV above Ev, band holes leaving the Schottky contact at 10 cm/s, the ion pairs added from 10 nm below the contact, Schottky reverse leakage (thermionic + WKB tunneling) at every output, 0.1 nm contact cells and outputs every 30 s to 1 h: immobile STH1, Schottky-contact velocities 1e7 (e-), 10 (h+) and 0 cm/s (STH1), self-trapping at 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2; beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs from 0.01 to 9 um), then held at -100 V to t = 1e6 s';
problem.material.carrier_dE(sth) = sth_level_eV;
problem.boundary_conditions.carrier_surface_velocity_left_cm_s(hole) = schottky_hole_velocity_cm_s;
problem.boundary_conditions.schottky_tunneling_mass = tunneling_mass;
problem.boundary_conditions.schottky_ifl_eps_r = image_force_eps_r;
problem.boundary_conditions.schottky_richardson_A_cm2K2 = richardson_A_cm2K2;
problem.mesh.mesh_h0_nm = contact_cell_nm;
problem.stages(2).add_at_start.x_from_um = pairs_from_um;
problem.stages(2).output_times_s = unique([problem.stages(2).output_times_s(:)', extra_output_times_s]);
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v7_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v7_problem.json'));
