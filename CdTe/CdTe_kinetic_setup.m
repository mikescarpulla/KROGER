function [conditions, defects, rxns, precips] = CdTe_kinetic_setup(insert_negative_U)
% CdTe problem for the kinetic codes (KROGER.DK, KROGER.D3RP1D, precipitates):
% physical constants, the native-defect database CdTe_Intuon_natives.mat,
% band, carrier and transport parameters (placeholders), the standard
% reaction network (rxns_generate) and a Te precipitate definition
% (Te_i attach; the defaults can be changed by the caller).
% insert_negative_U = true (default) inserts the metastable intermediate
% chargestates of the negative-U centers V_Te and Te_Cd (U = -0.3 eV,
% placeholder; defects_db_insert_intermediates).
% Used by the CdTe kinetic-SQ script, D3RP_CdTe_Te_precipitates_example and
% the examples; the scenario (ambient, temperatures, geometry) is set by the
% caller.
if nargin < 1
    insert_negative_U = true;
end
here = fileparts(mfilename('fullpath'));
conditions = KROGER_physical_constants();
defects = defects_db_load(fullfile(here, 'CdTe_Intuon_natives.mat'));
if insert_negative_U
    defects = defects_db_insert_intermediates(defects, 'all', -0.3);
end
conditions.vib_ent_flag = 'Off';
conditions.T_dep_bands_flag = 'On';
conditions.TRef = 300;
conditions.Eg0 = 1.606;
conditions.varshini_a = 4.0e-4;
conditions.varshini_b = 160;
conditions.EcT_fraction = 0.5;
conditions.NcRef = 7.5e17;
conditions.NvRef = 1.8e19;
conditions.EgRef = 1.5;
conditions.EvRef = 0;
conditions.Boltz_or_FD_flag = 'Hybrid';
conditions.FD_threshold_kT = 3;
conditions.FD_blend_kT = 1;
conditions.eps_r = 10.4;
conditions.num_sites = 1.47e22*ones(4, 1);
conditions.carrier_names = {'e^{-}', 'h^{+}'};
conditions.carrier_kind = {'band', 'band'};
conditions.carrier_q = [-1 1];
conditions.carrier_band_ref = {'CB', 'VB'};
conditions.carrier_dE = [0 0];
conditions.carrier_N_ratio = [1 1];
conditions.carrier_site_index = [NaN NaN];
conditions.carrier_degen = [1 1];
conditions.carrier_mstar_th = [0.1 0.8];
conditions.carrier_mu300 = [1000 80];
conditions.carrier_mu_Texp = [-1.5 -1.5];
conditions.carrier_hop_D0 = [NaN NaN];
conditions.carrier_hop_Em = [NaN NaN];
conditions.mediated_diffusion_flag = 'Off';
conditions.kinetic_defect_list = {};
conditions.T_anneal = 1173;            % reference temperature of the reaction table (callers set their own)
gen.nu0_attempt = 1e13;
gen.r_capture_cm = 0.5e-7;
gen.coulomb_flag = 1;
gen.complex_dissociation_flag = 'DetailedBalance';
gen.frenkel_flag = 'On';
gen.B_rad = 1e-10;
gen.relax_Ea = 0.5;
gen.interband_k0 = 1e13;
gen.polaron_nu0 = 1e13;
gen.polaron_E_trap = [NaN NaN];
gen.polaron_sigma = [NaN NaN];
rl = rxns_generate(defects, conditions, gen);
rxns = rxns_finalize(rl, defects, conditions, 'CdTe_Intuon_natives.mat');
precips = precips_new('Te_precips');
precips.unit_element_names = {'Te'};
precips.unit_element_counts = 1;
precips.Omega = 3.40e-23;
precips.gamma = [];
precips.g_unit_T = 300;
precips.g_unit = 0;
precips.attach_names = {'Te_{I,split}'};
precips.N_explicit = 50;
precips.N_max = 1e9;
precips.bin_ratio = 1.25;
end
