function [conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters)
% conditions, defects and rxns of the made-up binary semiconductor AB for the
% examples E22-E24 (KROGER.D3RP1D, KROGER.D3RP1D_TD).  Band gap 2 eV, a
% shallow acceptor X on the B site (X_B, immobile) and a shallow interstitial
% donor M (M_i, mobile); the interstitial occupancy is limited by site
% exclusion (conditions.site_exclusion_site_types), so M_i saturates at the
% interstitial site density.
% Surfaces: left (x = 0) Fermi level pinned at left_EF_above_Ev_eV above Ev
% (midgap) for electrons and holes, no flux of M_i; right (x = L) ohmic for
% electrons and holes (flat bands, equilibrium carrier densities) and M_i
% held at right_donor_concentration_cm3 (D3RP_hypothetical_AB_right_donor_contact.m).
% parameters: D3RP_hypothetical_AB_parameters() (default).
if nargin < 1
    parameters = D3RP_hypothetical_AB_parameters();
end
siteInterstitial = 3;
conditions = KROGER_physical_constants();
% material
conditions.T_anneal = parameters.T_K;
conditions.T_dep_bands_flag = 'Off';
conditions.TRef = 300;
conditions.EgRef = parameters.band_gap_eV;
conditions.EvRef = 0;
conditions.NcRef = parameters.Nc_cm3;
conditions.NvRef = parameters.Nv_cm3;
conditions.Boltz_or_FD_flag = 'Boltz';
conditions.eps_r = parameters.eps_r;
conditions.vib_ent_flag = 'Off';
conditions.num_sites = [parameters.site_density_A_cm3; parameters.site_density_B_cm3; parameters.interstitial_site_density_cm3];
conditions.site_exclusion_site_types = siteInterstitial;
conditions.carrier_names = {'e^{-}', 'h^{+}'};
conditions.carrier_kind = {'band', 'band'};
conditions.carrier_q = [-1 1];
conditions.carrier_band_ref = {'CB', 'VB'};
conditions.carrier_dE = [0 0];
conditions.carrier_N_ratio = [1 1];
conditions.carrier_site_index = [NaN NaN];
conditions.carrier_degen = [1 1];
conditions.carrier_mstar_th = [parameters.electron_thermal_mass parameters.hole_thermal_mass];
conditions.carrier_mu300 = [parameters.electron_mobility_cm2_Vs parameters.hole_mobility_cm2_Vs];
conditions.carrier_mu_Texp = [0 0];
conditions.carrier_hop_D0 = [NaN NaN];
conditions.carrier_hop_Em = [NaN NaN];
conditions.mediated_diffusion_flag = 'Off';
conditions.kinetic_defect_list = {};
conditions.diffusion_anisotropy_flag = 'Off';
% initial state: uniform equilibrium with the X and M totals fixed
conditions.ambient_mu_function = 'D3RP_constant_ambient_mu';
conditions.init_mode = 'equilibrium';
conditions.init_mu = [0 0 NaN NaN];
conditions.fixed_element_names = {'X', 'M'};
conditions.fixed_element_concs = [parameters.acceptor_total_cm3 parameters.donor_total_cm3];
% surfaces: left closed to M (all mu NaN), right sets mu_M
conditions.ambient_left = [NaN NaN NaN NaN];
conditions.ambient_right = [NaN NaN NaN NaN];
conditions.EFs_ref = {'Ev', 'bulk'};
conditions.EFs_left_eV = parameters.left_EF_above_Ev_eV;
conditions.EFs_right_eV = 0;
conditions.surface_exchange_flag = 'Dirichlet';
conditions.surface_velocity_cm_s = 1;
conditions.surface_growth_flag = 'Off';
% geometry and output
conditions.thickness_um = parameters.thickness_um;
conditions.mesh_h0_nm = 1;
conditions.mesh_ratio = 1.1;
conditions.mesh_hmax_um = 0.1;
conditions.symmetry_flag = 'Off';
conditions.t_out = logspace(-12, -3, 37);
D3RP_Set_Solver_Defaults
conditions.solver.verbose = 0;

defects = D3RP_hypothetical_AB_database(parameters, conditions.kB);
% chargestate prefactors from the site densities and degeneracies
siteRatio = sort((ones(defects.num_cs, 1)*conditions.num_sites')./defects.cs_num_each_site, 2);
defects.cs_site_prefactor = siteRatio(:, 1);
defects.cs_tot_prefactor = defects.cs_degen_factor_config.*defects.cs_degen_factor_elec.*defects.cs_site_prefactor;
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
if isfield(parameters, 'auger_Cn_cm6_s')
    gen.auger_Cn_cm6_s = parameters.auger_Cn_cm6_s;
end
if isfield(parameters, 'auger_Cp_cm6_s')
    gen.auger_Cp_cm6_s = parameters.auger_Cp_cm6_s;
end
rxns = rxns_finalize(rxns_generate(defects, conditions, gen), defects, conditions, 'hypothetical_AB');
conditions = D3RP_hypothetical_AB_right_donor_contact(conditions, defects, rxns, parameters.right_donor_concentration_cm3);
end
