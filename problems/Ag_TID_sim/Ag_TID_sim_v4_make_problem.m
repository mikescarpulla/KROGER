%% Ag_TID_sim_v4_make_problem.m
% Writes version 4 of the Ag_TID_sim problem (Ag_TID_sim_v4_problem.json)
% from version 3 (Ag_TID_sim_v3_problem.json, Ag_TID_sim_v3_make_problem.m)
% with these changes and nothing else:
%   - the anonymous midgap defect is acceptor-like, A_{mid} (0/-1), with its
%     level where the v1-v3 donor-like D_{mid} (+1/0) had it (midgap at
%     300 K); it is still immobile and made of the fictitious element X
%   - 1e15 cm^-3 of it in both layers (fixed total of X; v1-v3: 0)
%   - its capture cross sections: 1e-21 cm2 for e- on A^0 and 1e-15 cm2 for
%     h+ on A^- (emission by detailed balance); it has no reaction with STH1
% The band hole mobility stays 1 cm2/Vs (as in v1-v3), the STH1 mobility
% 1e-5 cm2/Vs, the Schottky-contact velocities 1e7, 10 and 1 cm/s (e-, h+,
% STH1), self-trapping 1e12 s^-1 and STH1 + e- at sigma = 1e-21 cm2.
% The databases are written as Ag_TID_sim_v4_defects.json (from the v1
% defect database) and Ag_TID_sim_v4_rxns.json (from the v3 reaction
% database: its two SRH reactions use the same chargestate slots, A^0 + e-
% -> A^- and A^- + h+ -> A^0).  Run with Ag_TID_sim_v4_run.m (or
% D3RP_problem_run('Ag_TID_sim_v4_problem.json')), or with pyKROGER
% (problems/ag_tid_sim/ag_tid_sim_v4_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v4_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 3
trap_density_cm3 = 1e15;
electron_capture_sigma_cm2 = 1e-21;
hole_capture_sigma_cm2 = 1e-15;
old_names = {'D_{mid}', 'D_{mid}^{+1}', 'D_{mid}^{0}'};   % chargestate names are replaced before the defect name
new_names = {'A_{mid}', 'A_{mid}^{0}', 'A_{mid}^{-1}'};

%% defect database: the v1 donor turned into an acceptor at the same level
source = kroger_json_read(fullfile(here, 'Ag_TID_sim_defects.json'));
defects = source.defects;
level_eV = defects.cs_Eform(2) - defects.cs_Eform(1);
neutral_Eform_eV = defects.cs_Eform(2);
defects.defect_names = new_names(1);
defects.cs_names = new_names(2:3);
defects.cs_q = [0, -1];
defects.cs_Eform = [neutral_Eform_eV, neutral_Eform_eV + level_eV];
defects_db_save(fullfile(here, 'Ag_TID_sim_v4_defects.json'), defects, 'Ag_TID_sim_v4 defect database (Ag_TID_sim_v4_make_problem.m): the midgap acceptor A_{mid} (0/-1) at the level of the v1 donor');
fprintf('A_{mid} (0/-1) level %.4f eV on the absolute scale\n', level_eV);

%% reaction database: v3 with the acceptor's names and cross sections
source = kroger_json_read(fullfile(here, 'Ag_TID_sim_v3_rxns.json'));
rxns = source.rxns;
for k = 1:rxns.num_rxns
    for j = [2, 3, 1]
        rxns.rxn_names{k} = strrep(rxns.rxn_names{k}, old_names{j}, new_names{j});
    end
end
for j = 2:numel(old_names)
    rxns.reactant_names(strcmp(rxns.reactant_names, old_names{j})) = new_names(j);
    rxns.product_names(strcmp(rxns.product_names, old_names{j})) = new_names(j);
end
electron_capture = find(strcmp(rxns.rxn_category, 'SRH_e'));
hole_capture = find(strcmp(rxns.rxn_category, 'SRH_h'));
rxns.sigma(electron_capture) = electron_capture_sigma_cm2;
rxns.sigma(hole_capture) = hole_capture_sigma_cm2;
rxns.notes{electron_capture} = sprintf('Ag_TID_sim_v4: sigma = %g cm2', electron_capture_sigma_cm2);
rxns.notes{hole_capture} = sprintf('Ag_TID_sim_v4: sigma = %g cm2', hole_capture_sigma_cm2);
rxns.defects_file = 'Ag_TID_sim_v4_defects.json';
rxns_save(fullfile(here, 'Ag_TID_sim_v4_rxns.json'), rxns, 'Ag_TID_sim_v4 reaction database (Ag_TID_sim_v4_make_problem.m): Ag_TID_sim_v3_rxns.json for the midgap acceptor A_{mid}, sigma 1e-21 cm2 (e-) and 1e-15 cm2 (h+)');
fprintf('%s\n', rxns.rxn_names{:});

%% problem: v3 with the new databases and 1e15 cm^-3 of the acceptor
problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v3_problem.json'));
problem.name = 'Ag_TID_sim_v4';
problem.description = 'Ag_TID_sim_v3 with 1e15 cm^-3 of a midgap acceptor A_{mid} (0/-1; sigma 1e-21 cm2 for e-, 1e-15 cm2 for h+, no reaction with STH1): STH1 mobility 1e-5 cm2/Vs, Schottky-contact surface recombination velocities 1e7 (e-), 10 (h+) and 1 cm/s (STH1), self-trapping at 1e12 s^-1, STH1 + e- at sigma = 1e-21 cm2; beta-Ga2O3 Schottky diode (7 um at 1e16 cm^-3 on 2 um at 5e18 cm^-3, 300 K) ramped to -100 V in 1 s and struck at t = 1 s by a heavy ion (5e18 cm^-3 electron-hole pairs through the structure), then held at -100 V to t = 1e6 s';
problem.defects_file = 'Ag_TID_sim_v4_defects.json';
problem.rxns_file = 'Ag_TID_sim_v4_rxns.json';
problem.initial_conditions.fixed_element_concs = trap_density_cm3;
for k = 1:numel(problem.layers)
    problem.layers(k).fixed_element_concs = trap_density_cm3;
end
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v4_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v4_problem.json'));
