function sections = D3RP_problem_sections()
% Which conditions fields go in which section of a D3RP problem definition
% (D3RP_problem_from_conditions.m, D3RP_problem_conditions.m).  Each field
% name keeps its conditions name (README_D3RP.md describes them); fields not
% listed here go in the section 'other'.  The physical constants (q, h, kB,
% mo, eps0) are not stored: KROGER_physical_constants.m sets them.
%   material             temperature, bands, statistics, dielectric
%                        constant, lattice, sites, electronic carriers
%   kinetics             simulated defects, diffusion options, frozen species
%   layers               conditions.layers (D3RP_layers.m), a section of its own
%   boundary_conditions  surface Fermi levels, contact recombination
%                        velocities, ambients, surface exchange and growth
%   initial_conditions   initial bulk state and fixed element totals
%   mesh                 thickness (without layers), device area and mesh
%                        controls
%   solver               conditions.solver (D3RP_Set_Solver_Defaults.m)
%   stages               the time-dependent conditions, one entry per stage
%                        (D3RP_problem_run.m): bias, light, output times and
%                        concentrations added at the start of the stage;
%                        interfaces (conditions.interfaces,
%                        D3RP_interface_reactions_build.m) from that stage on
sections.material = {'T_anneal', 'TRef', 'EgRef', 'EvRef', 'NcRef', 'NvRef', 'T_dep_bands_flag', 'Eg0', 'varshini_a', 'varshini_b', 'EcT_fraction', 'Boltz_or_FD_flag', 'FD_threshold_kT', 'FD_blend_kT', 'eps_r', 'electron_affinity_eV', 'vibent_T0', 'vib_ent_flag', 'vibent_f_S', 'lattice_constants_A', 'lattice_angles_deg', 'num_sites', 'site_exclusion_site_types', 'carrier_names', 'carrier_kind', 'carrier_q', 'carrier_band_ref', 'carrier_dE', 'carrier_N_ratio', 'carrier_site_index', 'carrier_degen', 'carrier_mstar_th', 'carrier_mu300', 'carrier_mu_Texp', 'carrier_hop_D0', 'carrier_hop_Em', 'carrier_vsat_cm_s', 'carrier_vsat_beta', 'band_gap_fit_T_range_K', 'breakdown_field_V_cm'};
sections.kinetics = {'kinetic_defect_list', 'mediated_diffusion_flag', 'mediated_diffusion_norm', 'diffusion_anisotropy_flag', 'depth_direction', 'frozen_species_names', 'frozen_processes', 'trap_field_enhancement_reactions', 'trap_field_enhancement_mass_electron', 'trap_field_enhancement_mass_hole', 'trap_poole_frenkel_reactions', 'trap_poole_frenkel_eps_r', 'heterojunction_thermionic_flag', 'band_to_band_tunneling_prefactor', 'band_to_band_tunneling_field_V_cm', 'band_to_band_tunneling_power'};
sections.boundary_conditions = {'EFs_ref', 'EFs_left_eV', 'EFs_right_eV', 'carrier_surface_velocity_left_cm_s', 'carrier_surface_velocity_right_cm_s', 'ambient_mu_function', 'ambient_left', 'ambient_right', 'mu_surface_extra', 'surface_exchange_flag', 'surface_velocity_cm_s', 'surface_growth_flag', 'growth_element', 'growth_element_sites', 'T_dep_matrix_mu_flag', 'P_units', 'P_tot', 'mu_O_fixed', 'mu_Ga2O3', 'schottky_tunneling_mass', 'schottky_ifl_eps_r', 'schottky_richardson_A_cm2K2', 'schottky_field_depth_nm', 'schottky_thermionic_emission_contact', 'schottky_tunneling_feedback', 'schottky_tunneling_exit_spread', 'schottky_trap_tunneling_reactions', 'schottky_trap_tunneling_depth_nm', 'schottky_trap_tunneling_coupling', 'schottky_barriers', 'schottky_tunneling_mass_hole', 'schottky_richardson_hole_A_cm2K2', 'image_potential_flag', 'image_potential_cutoff_nm'};
sections.initial_conditions = {'init_mode', 'init_mu', 'ambient_init', 'T_init', 'fixed_element_names', 'fixed_element_concs', 'init_user_cbulk', 'init_user_C', 'precips_init_cells'};
sections.mesh = {'thickness_um', 'device_area_cm2', 'mesh_h0_nm', 'mesh_ratio', 'mesh_hmax_um', 'symmetry_flag'};
% fields of a stage (the time-dependent conditions); output_times_s is
% conditions.t_out of that stage; the old bias_series_resistance_ohm_cm2 is
% listed so that the checker refuses it with the conversion to ohm
sections.stage = {'name', 'output_times_s', 'add_at_start', 'bias_times_s', 'bias_voltages_V', 'bias_function', 'bias_sine_offset_V', 'bias_sine_amplitude_V', 'bias_sine_frequency_Hz', 'bias_breakpoints_s', 'bias_dV_max', 'bias_dt_max_s', 'bias_series_resistance_ohm', 'bias_series_resistance_ohm_cm2', 'light_photon_flux_cm2_s', 'light_absorption_cm', 'light_side', 'light_reflectance', 'light_times_s', 'light_factors', 'generation_function', 'expect_equilibrium', 'steady_state', 'interfaces', 'defect_generation', 'defect_generation_dfactor_max', 'T_anneal', 'T_anneal_times_s', 'T_anneal_dT_max_K', 'temperature_times_s', 'temperature_K', 'temperature_dT_max_K', 'self_heating_flag', 'self_heating_thermal_resistance_K_W', 'self_heating_heat_capacity_J_K', 'self_heating_power_W', 'self_heating_power_times_s', 'self_heating_dT_max_K'};
sections.constants = {'q', 'h', 'kB', 'mo', 'eps0'};
% index fields: 1-based in the problem file (MATLAB), 0-based in pyKROGER
sections.index_fields = {'carrier_site_index', 'site_exclusion_site_types', 'growth_element_sites'};
end
