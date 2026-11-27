%% D3RP_Ga2O3_Build_Reactions.m
% Builds the reaction database (struct 'rxns' in a .mat file) used by the
% D3RP simulation.  rxns is the master list of the reaction network:
% the simulation uses exactly the open, non-frozen reactions stored in it,
% and every reaction parameter is stored only there.
%
% Steps:
%   1) generate the standard network for every defect in the defect database
%      (SRH capture/emission, band-to-band, STH trapping/recombination, V_Ga
%      relaxation, complex formation, Frenkel pairs)
%   2) curate it in the section marked USER EDITS (change parameters, freeze
%      or close reactions, add reactions)
%   3) check charge/atom balance and save
% The saved file can also be edited directly in MATLAB (load, change rxns
% fields, save); rxns_load accepts it as long as the arrays keep
% one row per reaction.  Species are identified by name; the index arrays
% (reactants, products) refer to the defect database named in
% rxns.defects_file (codes -1 e-, -2 h+, -3 STH1, -4 STH2, 0 empty).
%
% Mike Scarpulla group / D3RP, November 2026

clear all
clc

%% KROGER core (shared carrier statistics, Fermi-Dirac functions) on the path
addpath(fullfile('..', 'core'))

%% physical constants (same as KROGER)
conditions.q = 1.602176565e-19;
conditions.h = 6.62606957e-34;
conditions.kB = 8.6173324e-5;
conditions.mo = 9.1093837e-31;
conditions.eps0 = 8.8541878128e-14;    % F/cm

%% defect database and output file
defects_fname = 'Ga2O3_D3RP_defects_11262026.mat';
rxns_fname = 'Ga2O3_D3RP_rxns_11262026.mat';
defects = defects_db_load(defects_fname);

%% conditions (species list: band parameters, STH switch, T_anneal for the
%% balance check and the printed dG table)
D3RP_Ga2O3_Set_Material_Conditions
D3RP_Ga2O3_Set_Thermo_Conditions
D3RP_Ga2O3_Set_Kinetic_Conditions

%% generation parameters (stored in rxns, nowhere else)
gen.nu0_attempt = 1e13;              % s^-1, V_Ga relaxation and 'Eb_attempt'
gen.r_capture_cm = 0.5e-7;           % 5 A - placeholder
gen.coulomb_flag = 1;                % Debye-Smoluchowski factor for charged pairs
gen.complex_dissociation_flag = 'DetailedBalance';    % or 'Eb_attempt' (kb = nu0*exp(-Eb/kBT), not detailed balanced)
gen.frenkel_flag = 'On';
gen.B_rad = 1e-11;                   % band-to-band coefficient (cm3/s)
gen.relax_Ea = 0.5;                  % unrelaxed V_Ga -> split configuration (eV) - placeholder
gen.interband_k0 = 1e13;            % interband / intervalley transfer (s^-1), if several bands of one sign
% self-trapped carriers: one entry per carrier of conditions.carrier_names
% (here e-, h+, STH1, STH2; entries of band carriers are ignored)
gen.polaron_nu0 = 1e13;              % self-trapping attempt frequency (s^-1)
gen.polaron_E_trap = [NaN NaN 0.1 0.1];      % self-trapping barrier (eV); detrapping = E_trap + carrier_dE (E_relax)
gen.polaron_sigma = [NaN NaN 1e-14 1e-14];   % capture of opposite-sign band carriers by the polaron (cm2)

%% 1) standard network
rl = rxns_generate(defects, conditions, gen);
fprintf('Generated %d reactions\n', numel(rl.name));

%% 2) USER EDITS ------------------------------------------------------------
% Find reactions by name or category (regular expressions), e.g.
%   k = rxns_find(rl, 'SRH e: V_\{Ga2\}\^\{-2\}');
%   rl.sigma(k) = 3e-15;                         % change a capture cross section
%   k = rxns_find(rl, '^frenkel$', 'rxn_category');
%   rl.frozen(k) = true;                         % keep in the file, rate = 0
%   rl.open(k) = false;                          % or remove from the network
%   k = rxns_find(rl, 'complex: V_\{Ga2\}\^\{-3\} \+ Sn');
%   rl.capture_radius(k) = 1e-7;
%   rl.E_activation(k) = 0.2;                    % extra barrier on kf (and kb)
% Add a reaction (species by name; repeat a name for stoichiometry 2), e.g.
%   par = struct('k0', 1e13, 'E_activation', 1.2);
%   rl = rxns_add(rl, {'V_{Ga1}^{-3}'}, {'V_{Ga2}^{-3}'}, 'arrhenius', par, 'site exchange V_Ga1 -> V_Ga2', 'user');
%   par = struct('capture_radius', 0.7e-7, 'kb_mode', 'delta_G', 'delta_G', -1.1);
%   rl = rxns_add(rl, {'V_{Ga2}^{-3}', 'Sn_{Ga}^{+1}'}, {'V_{Ga2}-Sn_{Ga}^{-2}'}, 'diffusion', par, '', 'user');
% ---------------------------------------------------------------------------

%% 3) check and save
rxns = rxns_finalize(rl, defects, conditions, defects_fname);
rxns_print(rxns, defects, conditions);
save(rxns_fname, 'rxns', '-v7');
fprintf('\nSaved %d reactions to %s\n', rxns.num_rxns, rxns_fname);
