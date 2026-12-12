%% Ag_TID_sim_build_databases.m
% Builds the defect and reaction databases of the Ag_TID_sim problem (a
% beta-Ga2O3 Schottky diode struck by a heavy ion, Ag_TID_sim_problem.json):
% a simplified copy of the beta-Ga2O3 D3RP databases with only
%   - the band electrons e^{-} and holes h^{+} and the self-trapped hole
%     STH_{1}^{+1} (on O1 sites, 0.4 eV above Ev) of the Ga2O3 carrier list
%     (D3RP_Ga2O3_Set_Material_Conditions.m; STH_{2} is dropped), and
%   - one anonymous donor-like defect D_{mid} (+1/0) with its level at midgap
%     at 300 K, immobile, made of the fictitious element X (one X per
%     defect, on the generic interstitial site 'i'), so that its total is set
%     through the fixed total of X.  The absolute formation energy of D_{mid}
%     does not matter because that total is fixed.
% The reactions are those the Ga2O3 reaction builder (D3RP_Ga2O3_Build_
% Reactions.m) generates for these species, with the same parameters except
% where noted:
%   SRH capture and emission of e^{-} and h^{+} by D_{mid} (placeholder cross
%   sections of rxns_default_sigma: 1e-14 cm2 for e^{-} on D^{+1}, 1e-15 cm2
%   for h^{+} on D^{0}), band-to-band recombination (B = 1e-11 cm3/s,
%   placeholder), self-trapping h^{+} -> STH_{1}^{+1} with kf = 1e12 s^-1 at
%   any T (no barrier; the Ga2O3 database has 1e13*exp(-0.1 eV/kBT)), and
%   STH_{1}^{+1} + e^{-} -> 0 with a capture cross section of 1e-18 cm2 (the
%   Ga2O3 database has 1e-14 cm2).  Every reverse rate follows from
%   detailed balance (kb_mode 'DetailedBalance').
% Writes Ag_TID_sim_defects.mat and Ag_TID_sim_rxns.mat in this folder, and
% the same databases as plain-text KROGER JSON (Ag_TID_sim_defects.json,
% Ag_TID_sim_rxns.json, defects_db_save.m and rxns_save.m), which pyKROGER
% reads too.
% Python twin: pyKROGER_v2.0/problems/ag_tid_sim/ag_tid_sim_build_databases.py
%
% Mike Scarpulla group / KROGER.D3RP1D-TD, December 2026

clear all
clc

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'core'))
addpath(fullfile(here, '..', '..', 'D3RP'))

defects_fname = fullfile(here, 'Ag_TID_sim_defects.mat');
rxns_fname = fullfile(here, 'Ag_TID_sim_rxns.mat');
defects_json_fname = fullfile(here, 'Ag_TID_sim_defects.json');
rxns_json_fname = fullfile(here, 'Ag_TID_sim_rxns.json');

%% material conditions of beta-Ga2O3, with the carriers e-, h+, STH1 only
conditions = KROGER_physical_constants();
D3RP_Ga2O3_Set_Material_Conditions
kept_carriers = 1:3;
conditions.carrier_names = conditions.carrier_names(kept_carriers);
conditions.carrier_kind = conditions.carrier_kind(kept_carriers);
conditions.carrier_q = conditions.carrier_q(kept_carriers);
conditions.carrier_band_ref = conditions.carrier_band_ref(kept_carriers);
conditions.carrier_dE = conditions.carrier_dE(kept_carriers);
conditions.carrier_N_ratio = conditions.carrier_N_ratio(kept_carriers);
conditions.carrier_site_index = conditions.carrier_site_index(kept_carriers);
conditions.carrier_degen = conditions.carrier_degen(kept_carriers);
conditions.carrier_mstar_th = conditions.carrier_mstar_th(kept_carriers);
conditions.carrier_mu300 = conditions.carrier_mu300(kept_carriers);
conditions.carrier_mu_Texp = conditions.carrier_mu_Texp(kept_carriers);
conditions.carrier_hop_D0 = conditions.carrier_hop_D0(kept_carriers);
conditions.carrier_hop_Em = conditions.carrier_hop_Em(kept_carriers);
conditions.kinetic_defect_list = {};
conditions.mediated_diffusion_flag = 'Off';
conditions.diffusion_anisotropy_flag = 'Off';
conditions.T_anneal = 300;

%% the anonymous midgap donor D_{mid}
% level (+1/0) at midgap at 300 K on KROGER's absolute energy scale
% (0 = VBM at 0 K); E_form(+1) = E_form(0) - level
level_temperature_K = 300;
bands = kinetic_band_params(level_temperature_K, conditions);
donor_level_eV = 0.5*(bands.Ec + bands.Ev);
Eform_neutral_eV = 3.0;
site_interstitial = 9;
source.element_names = {'Ga', 'O', 'X'};
source.defect_names = {'D_{mid}'};
source.cs_names = {'D_{mid}^{+1}', 'D_{mid}^{0}'};
source.cs_q = [1; 0];
source.cs_Eform = [Eform_neutral_eV - donor_level_eV; Eform_neutral_eV];
source.cs_dm = [0 0 1; 0 0 1];
num_each_site = zeros(1, numel(conditions.num_sites));
num_each_site(site_interstitial) = 1;
source.cs_num_each_site = [num_each_site; num_each_site];
source.cs_indices_lo = 1;
source.cs_indices_hi = 2;
source.cs_degen_factor_elec = [1; 1];
source.cs_degen_factor_config = [1; 1];
source.cs_Do = [0; 0];
source.cs_Emigration = [0; 0];
defects = defects_db_load(source);
% chargestate prefactors from the site densities and degeneracies
site_ratio = sort((ones(defects.num_cs, 1)*conditions.num_sites')./defects.cs_num_each_site, 2);
defects.cs_site_prefactor = site_ratio(:, 1);
defects.cs_tot_prefactor = defects.cs_degen_factor_config.*defects.cs_degen_factor_elec.*defects.cs_site_prefactor;
fprintf('D_{mid} (+1/0) level: %.4f eV on the absolute scale, Ec - %.4f eV, Ev + %.4f eV at %g K\n', donor_level_eV, bands.Ec - donor_level_eV, donor_level_eV - bands.Ev, level_temperature_K);

%% reaction network (generation parameters of D3RP_Ga2O3_Build_Reactions.m,
%% with the changes listed above)
gen.nu0_attempt = 1e13;
gen.r_capture_cm = 0.5e-7;
gen.coulomb_flag = 1;
gen.complex_dissociation_flag = 'DetailedBalance';
gen.frenkel_flag = 'On';
gen.B_rad = 1e-11;                       % band-to-band coefficient (cm3/s) - placeholder
gen.relax_Ea = 0.5;
gen.interband_k0 = 1e13;
gen.polaron_nu0 = 1e12;                  % self-trapping rate of a band hole (s^-1)
gen.polaron_E_trap = [NaN NaN 0];        % no self-trapping barrier: kf = 1e12 s^-1
gen.polaron_sigma = [NaN NaN 1e-18];     % STH1 + e- capture cross section (cm2)

rl = rxns_generate(defects, conditions, gen);
fprintf('Generated %d reactions\n', numel(rl.name));

%% USER EDITS (change parameters, freeze or close reactions, add reactions)

%% check balance, print and save
[~, defects_name, defects_ext] = fileparts(defects_fname);
rxns = rxns_finalize(rl, defects, conditions, [defects_name, defects_ext]);
rxns_print(rxns, defects, conditions);
defects_db_save(defects_fname, defects);
rxns_save(rxns_fname, rxns);
defects_db_save(defects_json_fname, defects, 'Ag_TID_sim defect database (Ag_TID_sim_build_databases.m)');
rxns_save(rxns_json_fname, rxns, 'Ag_TID_sim reaction database (Ag_TID_sim_build_databases.m)');
fprintf('\nSaved %d chargestates to %s (and .json) and %d reactions to %s (and .json)\n', defects.num_cs, defects_fname, rxns.num_rxns, rxns_fname);
