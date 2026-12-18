function fields = D3RP_material_fields()
% The fields of a material definition file (format "KROGER material 1",
% D3RP_material_load.m; pyKROGER: pykroger.d3rp.material_files).
%   material     the material properties, with their conditions names
%   description  the fields that describe the file (not properties)
%   database     the database names a material may not give: the layers
%                name them (D3RP_layer_database_names.m), so one material
%                can be run with different databases
%   band         the properties that follow each layer's own material (the
%                bands and the permittivity); the others are taken from the
%                reference material in every layer
%   text_list    lists of text
%   layer_band   the band fields of a layer (D3RP_layer_band_inputs.m) that
%                D3RP_material_conditions.m writes
%   gradings     the grading profiles of a layer of two materials
fields.material = {'TRef', 'EgRef', 'EvRef', 'NcRef', 'NvRef', 'T_dep_bands_flag', 'Eg0', 'varshini_a', 'varshini_b', 'EcT_fraction', 'eps_r', 'electron_affinity_eV', 'vibent_T0', 'lattice_constants_A', 'lattice_angles_deg', 'num_sites', 'site_exclusion_site_types', 'carrier_names', 'carrier_kind', 'carrier_q', 'carrier_band_ref', 'carrier_dE', 'carrier_N_ratio', 'carrier_site_index', 'carrier_degen', 'carrier_mstar_th', 'carrier_mu300', 'carrier_mu_Texp', 'carrier_hop_D0', 'carrier_hop_Em', 'carrier_vsat_cm_s', 'carrier_vsat_beta', 'band_gap_fit_T_range_K', 'breakdown_field_V_cm'};
fields.description = {'format', 'name', 'description', 'sources'};
% databases are named by the layers (and interfaces), never by a material
fields.database = {'defect_database', 'reaction_database'};
fields.band = {'TRef', 'EgRef', 'EvRef', 'NcRef', 'NvRef', 'T_dep_bands_flag', 'Eg0', 'varshini_a', 'varshini_b', 'EcT_fraction', 'eps_r', 'electron_affinity_eV', 'band_gap_fit_T_range_K', 'breakdown_field_V_cm'};
fields.text_list = {'carrier_names', 'carrier_kind', 'carrier_band_ref'};
fields.layer_band = {'electron_affinity_eV', 'band_gap_eV', 'Nc_cm3', 'Nv_cm3', 'eps_r'};
fields.gradings = {'linear'};
end
