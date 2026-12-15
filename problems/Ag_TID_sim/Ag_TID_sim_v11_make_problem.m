%% Ag_TID_sim_v11_make_problem.m
% Writes version 11 of the Ag_TID_sim problem (Ag_TID_sim_v11_problem.json)
% from version 10 (Ag_TID_sim_v10_problem.json, Ag_TID_sim_v10_make_problem.m)
% with these changes and nothing else:
%   - the defect of the fictitious element X is a donor-like electron trap
%     X_{trap} (+1/0) at Ec - 0.80 eV (Ec of the band model at 300 K),
%     immobile, 2e15 cm^-3 in both layers (fixed total of X; v10: 0).  The
%     level and density are those of the deep electron traps of the
%     ion-strike study (Ec - 0.80 to 0.90 eV, 2e15 cm^-3), the only traps
%     there that gave a delayed rise of the leakage
%   - its capture cross sections 1e-15 cm2 for e- on X^+ (attractive) and
%     for h+ on X^0 (neutral), the rule for a zero or attractive charge
%     (emission by detailed balance); it has no reaction with STH1
%   - stage 1 is the steady state under the ion beam at -100 V (solver
%     1D.SS, steady_state true): both have been on for a long time before
%     t = 0.  The beam is a uniform generation of 1.71e13 electron-hole
%     pairs cm^-3 s^-1 through the 9 um (light with absorption 1 cm^-1 and a
%     photon flux of 1.71e13 cm^-2 s^-1 from the Schottky side), the rate
%     that gives a beam-on leakage of about 1e-6 A/cm2 at -100 V, as measured
%     (the current at the Schottky face of the steady state: 0.95e-6 at
%     1.7e13, 1.13e-6 at 1.75e13; the ion-strike study's 1.2e14 gives 2.3e-2
%     here).  No voltage ramp: the
%     steady state solver finds the state at -100 V from the equilibrium at
%     0 V (by Newton, by continuation in the drive, or by time integration
%     when both fail)
%   - stage 2 closes the shutter (no generation) at -100 V and runs to
%     1e4 s, as in the measurement (t = 0 is the beam-on steady state at
%     shutter close)
% The databases are written as Ag_TID_sim_v11_defects.json (from the v1
% defect database) and Ag_TID_sim_v11_rxns.json (from the v3 reaction
% database, used by v10: its two SRH reactions use the same chargestate
% slots, X^+ + e- -> X^0 and X^0 + h+ -> X^+).  Everything else as v10.
% Run with Ag_TID_sim_v11_run.m (or D3RP_problem_run('Ag_TID_sim_v11_problem.json')),
% or with pyKROGER (problems/ag_tid_sim/ag_tid_sim_v11_run.py, the same file).
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_v11_make_problem.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

%% the changes from version 10
trap_depth_eV = 0.80;
trap_density_cm3 = 2e15;
electron_capture_sigma_cm2 = 1e-15;
hole_capture_sigma_cm2 = 1e-15;
beam_generation_cm3_s = 1.71e13;
beam_absorption_cm = 1;
bias_V = -100;
old_names = {'D_{mid}', 'D_{mid}^{+1}', 'D_{mid}^{0}'};   % chargestate names are replaced before the defect name
new_names = {'X_{trap}', 'X_{trap}^{+1}', 'X_{trap}^{0}'};

problem = D3RP_problem_load(fullfile(here, 'Ag_TID_sim_v10_problem.json'));
conditions = D3RP_problem_conditions(problem, here);
bands = kinetic_band_params(conditions.T_anneal, conditions);
level_eV = bands.Ec - trap_depth_eV;

%% defect database: the v1 donor D_{mid} (+1/0) renamed and moved to Ec - 0.80 eV
source = kroger_json_read(fullfile(here, 'Ag_TID_sim_defects.json'));
defects = source.defects;
neutral_Eform_eV = defects.cs_Eform(2);
defects.defect_names = new_names(1);
defects.cs_names = new_names(2:3);
defects.cs_Eform = [neutral_Eform_eV - level_eV, neutral_Eform_eV];
defects_db_save(fullfile(here, 'Ag_TID_sim_v11_defects.json'), defects, 'Ag_TID_sim_v11 defect database (Ag_TID_sim_v11_make_problem.m): the donor-like electron trap X_{trap} (+1/0) at Ec - 0.80 eV at 300 K');
fprintf('X_{trap} (+1/0) level %.4f eV above the VBM, Ec - %.4f eV\n', level_eV, bands.Ec - level_eV);

%% reaction database: v3 (used by v10) with the trap's names and cross sections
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
rxns.notes{electron_capture} = sprintf('Ag_TID_sim_v11: sigma = %g cm2 (attractive)', electron_capture_sigma_cm2);
rxns.notes{hole_capture} = sprintf('Ag_TID_sim_v11: sigma = %g cm2 (neutral)', hole_capture_sigma_cm2);
rxns.defects_file = 'Ag_TID_sim_v11_defects.json';
rxns_save(fullfile(here, 'Ag_TID_sim_v11_rxns.json'), rxns, 'Ag_TID_sim_v11 reaction database (Ag_TID_sim_v11_make_problem.m): Ag_TID_sim_v3_rxns.json for the electron trap X_{trap}, sigma 1e-15 cm2 (e-) and 1e-15 cm2 (h+)');
fprintf('%s\n', rxns.rxn_names{:});

%% problem: v10 with the new databases, 2e15 cm^-3 of the trap and the two stages
problem.name = 'Ag_TID_sim_v11';
problem.description = 'Ag_TID_sim_v10 with 2e15 cm^-3 of a donor-like electron trap X_{trap} (+1/0) at Ec - 0.80 eV (sigma 1e-15 cm2 for e- and h+, no reaction with STH1); stage 1: steady state (1D.SS) at -100 V under a uniform beam generation of 1.71e13 pairs cm^-3 s^-1 (beam-on leakage about 1e-6 A/cm2) through the 9 um; stage 2: beam off at -100 V to 1e4 s';
problem.defects_file = 'Ag_TID_sim_v11_defects.json';
problem.rxns_file = 'Ag_TID_sim_v11_rxns.json';
problem.solver = '1D.TD';
problem.initial_conditions.fixed_element_concs = trap_density_cm3;
for k = 1:numel(problem.layers)
    problem.layers(k).fixed_element_concs = trap_density_cm3;
end
resistance_ohm = problem.stages(1).bias_series_resistance_ohm;
dV_max = problem.stages(1).bias_dV_max;
beam_on = struct();
beam_on.name = 'steady state under the beam at -100 V';
beam_on.steady_state = true;
beam_on.output_times_s = [1e-3, 1];
beam_on.bias_times_s = 0;
beam_on.bias_voltages_V = bias_V;
beam_on.bias_dV_max = dV_max;
beam_on.bias_series_resistance_ohm = resistance_ohm;
beam_on.light_photon_flux_cm2_s = beam_generation_cm3_s/beam_absorption_cm;
beam_on.light_absorption_cm = beam_absorption_cm;
beam_on.light_side = 'left';
shutter_closed = struct();
shutter_closed.name = 'beam off at -100 V';
shutter_closed.output_times_s = 10.^((-60:40)/10);
shutter_closed.bias_times_s = 0;
shutter_closed.bias_voltages_V = bias_V;
shutter_closed.bias_dV_max = dV_max;
shutter_closed.bias_series_resistance_ohm = resistance_ohm;
problem.stages = {beam_on, shutter_closed};
D3RP_problem_save(fullfile(here, 'Ag_TID_sim_v11_problem.json'), problem);
fprintf('Saved %s\n', fullfile(here, 'Ag_TID_sim_v11_problem.json'));
