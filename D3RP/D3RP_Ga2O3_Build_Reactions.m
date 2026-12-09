%% D3RP_Ga2O3_Build_Reactions.m
% Builds the reaction database (struct 'rxns' in a .mat file) used by the
% KROGER.D3RP1D simulation.  rxns is the master list of the reaction network:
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

%% physical constants (core/KROGER_physical_constants.m)
conditions = KROGER_physical_constants();

%% defect database and output file
defects_fname = 'Ga2O3_D3RP_defects_12082026.mat';
rxns_fname = 'Ga2O3_D3RP_rxns_12082026.mat';
defects = defects_db_load(defects_fname);

%% conditions (species list: band parameters, STH switch, T_anneal for the
%% balance check and the printed dG table)
D3RP_Ga2O3_Set_Material_Conditions
D3RP_Ga2O3_Set_Thermo_Conditions
D3RP_Ga2O3_Set_Kinetic_Conditions

%% generation parameters (stored in rxns, nowhere else)
% attempt frequency (s^-1) of V_Ga relaxation and 'Eb_attempt': the value
% Kyrtsos et al. (PRB 95, 245202 (2017)), Frodason et al. (PRB 107, 024109
% (2023)) and Lee et al. (Phys. Rev. Mater. 8, 054603 (2024)) use (Frodason
% et al., APL Mater. 11, 041121 (2023), use 1e14 s^-1 from the Debye
% temperature 738 K for V_Ga-Sn_Ga dissociation, which this database takes
% from detailed balance instead)
gen.nu0_attempt = 1e13;
% capture radius 5 A, of the order of the lattice constant: the value of the
% trap-limited 2H diffusion model of beta-Ga2O3 (Knausgard Hommedal et al.,
% J. Appl. Phys. 135, 170902 (2024)).  With the Debye-Smoluchowski factor
% (coulomb_flag, eps_r = 10) V_Ga^3- + Sn_Ga^+ capture gets 33-38 A at
% 1050-1250 C; Frodason et al. (APL Mater. 2023) fitted 28-32 A.
gen.r_capture_cm = 0.5e-7;
gen.coulomb_flag = 1;                % Debye-Smoluchowski factor for charged pairs
gen.complex_dissociation_flag = 'DetailedBalance';    % or 'Eb_attempt' (kb = nu0*exp(-Eb/kBT), not detailed balanced)
gen.frenkel_flag = 'On';
gen.B_rad = 1e-11;                   % band-to-band coefficient (cm3/s) - placeholder
% unrelaxed V_Ga -> split configuration (eV): generic value for a split
% configuration without a computed barrier (the Ga2O3 ones are set below)
gen.relax_Ea = 0.5;
gen.interband_k0 = 1e13;            % interband / intervalley transfer (s^-1), if several bands of one sign
% self-trapped carriers: one entry per carrier of conditions.carrier_names
% (here e-, h+, STH1, STH2; entries of band carriers are ignored)
gen.polaron_nu0 = 1e13;              % self-trapping attempt frequency (s^-1)
gen.polaron_E_trap = [NaN NaN 0.1 0.1];      % self-trapping barrier (eV); detrapping = E_trap + carrier_dE (E_relax)
gen.polaron_sigma = [NaN NaN 1e-14 1e-14];   % capture of opposite-sign band carriers by the polaron (cm2)

%% 1) standard network (SRH cross sections: placeholders of rxns_default_sigma)
rl = rxns_generate(defects, conditions, gen);
fprintf('Generated %d reactions\n', numel(rl.name));

%% literature values the generator does not set
% barriers of unrelaxed V_Ga -> split configuration (eV), nudged elastic band
% for V_Ga^3- (Frodason et al., PRB 107, 024109 (2023), Table I: V_Ga1 -> ib
% 0.43, V_Ga1 -> ic 0.34, V_Ga2 -> ia 0.66 eV; Lee et al. (2024),
% arXiv:2402.09354 Table S2: 0.48, 0.31 and, from V_Ga1, 0.40 eV); the same
% barrier for every charge state
relax_split_patterns = {'-> V_\{Ga1,ib\}\^', '-> V_\{Ga1,ic\}\^', '-> V_\{Ga2,ia\}\^'};
relax_split_Ea = [0.43 0.34 0.66];
for k = 1:numel(relax_split_patterns)
    idx = rxns_find(rl, ['^relaxation: .* ' relax_split_patterns{k}]);
    noMatch = isempty(idx);
    if noMatch
        warning('no relaxation reaction matches %s', relax_split_patterns{k})
    end
    rl.E_activation(idx) = relax_split_Ea(k);
end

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
