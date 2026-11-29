function db = defects_db_new(src)
% Starts an empty D3RP defect database (KROGER format, newer field names)
% that inherits the element list and mu names from a source KROGER database.
db = struct();
db.element_names = src.element_names;
db.num_elements = numel(src.element_names);
hasMu = isfield(src, 'mu_names');
if hasMu
    db.mu_names = src.mu_names;
end
hasMuU = isfield(src, 'mu_names_with_units');
if hasMuU
    db.mu_names_with_units = src.mu_names_with_units;
end
db.cs_names = {};
db.cs_source_names = {};
db.cs_q = [];
db.cs_Eform = [];
db.cs_dm = zeros(0, db.num_elements);
db.cs_num_each_site = zeros(0, size(src.cs_num_each_site, 2));
db.cs_degen_factor_elec = [];
db.cs_degen_factor_config = [];
db.cs_site_prefactor = [];
db.cs_tot_prefactor = [];
db.cs_Do = [];
db.cs_Emigration = [];
db.cs_D_reference_direction = {};
db.cs_D_axes_prefactor = zeros(0, 3);
db.cs_D_axes_Eact = zeros(0, 3);
db.cs_formation_vibrational_entropy = {};
db.cs_diffusion_mediator_name = {};
db.cs_is_placeholder = false(0, 1);
db.defect_names = {};
db.defect_source_names = {};
db.cs_indices_lo = [];
db.cs_indices_hi = [];
db.defect_is_complex = false(0, 1);
db.defect_constituents = cell(0, 2);
db.defect_relax_parent = {};
db.defect_notes = {};
end
