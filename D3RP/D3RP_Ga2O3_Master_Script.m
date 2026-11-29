%% D3RP_Ga2O3_Master_Script.m
% Drift-diffusion-reaction (KROGER.D3RP1D) simulation of point defects, electrons,
% holes and self-trapped holes in a beta-Ga2O3 wafer during an isothermal
% anneal, built on the KROGER defect-database format.
%
% Physics (see README_D3RP.md for details):
%  - every defect chargestate, e-, h+, STH is a species with its own
%    electrochemical potential eta = g + kBT ln(c/N) + q*psi; fluxes are
%    driven by grad(eta) (chemical potential + chargestate x local potential)
%  - Poisson's equation solved fully coupled with all continuity equations
%  - reaction network from the rxns database (SRH capture/emission, V_Ga
%    relaxation, complex formation, Frenkel pairs, hole self-trapping, ...);
%    mass action, reverse rates by detailed balance with the KROGER
%    formation energies
%  - surfaces: pinned Fermi level + equilibrium with O2 at pO2 (mu_O from
%    G_O2, mu_Ga from the Ga2O3 formation reaction); Sn cannot leave
%  - floating wafer: no external bias or current
%
% Run section by section (as with KROGER) or all at once.

%% clear workspace and figures
clear all
close all
clc

%% KROGER core (shared carrier statistics, Fermi-Dirac functions) on the path
addpath(fullfile('..', 'core'))

%% constants, databases and conditions (D3RP_Ga2O3_setup.m)
% defects: KROGER format, built by D3RP_Ga2O3_Build_Database.m
% rxns:    master list of the reaction network, built (and curated) with
%          D3RP_Ga2O3_Build_Reactions.m
% conditions: the D3RP_Ga2O3_Set_* scripts (edit them to change the
%          scenario) and D3RP_Set_Solver_Defaults
[conditions, defects, rxns] = D3RP_Ga2O3_setup();

%% run the anneal
D3RP_sol = KROGER.D3RP1D(conditions, defects, rxns);

%% save and plot
save_fname = sprintf('D3RP_Ga2O3_T%dK_pO2_%g_t%gs.mat', round(conditions.T_anneal), conditions.ambient_left, conditions.t_out(end));
save(save_fname, 'D3RP_sol', 'conditions', 'defects', 'rxns', '-v7');
fprintf('Saved results to %s\n', save_fname);
D3RP_plot_results(D3RP_sol, defects, conditions);
