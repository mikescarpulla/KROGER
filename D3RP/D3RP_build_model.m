function setup = D3RP_build_model(conditions, defects, rxns, precips, layer_databases)
% Steps 1-2 of KROGER.D3RP1D (shared with KROGER.D3RP1D_TD): the model at
% conditions.T_anneal, with the species of conditions.frozen_species_names
% and conditions.frozen_processes.species held in place (no transport), every
% defect held in place when conditions.frozen_processes.defect_transport is
% true (kinetic_frozen_processes.m), site exclusion (D3RP_site_exclusion_setup.m)
% and precipitate cells when requested, and the initial bulk state.
% Returns a struct with model, cbulk (with the precipitate cells), E_ref,
% c_bulk_T_init, z0 (initial cells), has_precips and, for a layered wafer
% (conditions.layers), layer_bulk (c and EF of every layer's bulk state,
% D3RP_initial_bulk.m; [] otherwise).  layer_databases (optional): what each
% layer uses when the layers name their own databases
% (D3RP_layer_database_resolve.m; defects and rxns are then the union
% databases).
if nargin < 5
    layer_databases = [];
end
D3RP_material_check_resolved(conditions)
D3RP_interface_check_resolved(conditions)
T = conditions.T_anneal;
isAnisotropic = isfield(conditions, 'diffusion_anisotropy_flag') && strcmp(conditions.diffusion_anisotropy_flag, 'On');
noDepth = ~isfield(conditions, 'depth_direction') || isempty(conditions.depth_direction);
if isAnisotropic && noDepth
    error('KROGER.D3RP1D: diffusion_anisotropy_flag = ''On'' needs conditions.depth_direction, the crystallographic direction of the depth (e.g. ''(001)'', ''(-201)'' or ''[010]'')')
end
model = kinetic_network(defects, conditions, T, rxns);
% species frozen in place (e.g. the ions during a fast measurement)
frozenProcesses = kinetic_frozen_processes(conditions);
frozen = {};
if isfield(conditions, 'frozen_species_names')
    frozen = conditions.frozen_species_names;
end
for k = 1:numel(frozenProcesses.species)
    isListed = any(strcmp(frozen, frozenProcesses.species{k}));
    if ~isListed
        frozen{end+1} = frozenProcesses.species{k};
    end
end
for k = 1:numel(frozen)
    index = find(strcmp(model.names, frozen{k}));
    if isempty(index)
        error('conditions.frozen_species_names: %s is not a simulated species', frozen{k})
    end
    model.D_depth(index) = 0;
end
if ~isempty(frozen)
    fprintf('Frozen in place (no transport): %s\n', strjoin(frozen, ', '));
end
if frozenProcesses.defect_transport
    % every species that is not an electronic carrier
    model.D_depth(model.carrier == 0) = 0;
end
summary = kinetic_frozen_process_summary(frozenProcesses);
if ~isempty(summary)
    fprintf('Frozen processes: %s\n', summary);
end
rc = model.rxn_counts;
fprintf('KROGER.D3RP1D model at %.1f K: %d species, %d reactions (rxns database: %d closed, %d frozen, %d zero rate, %d with species not simulated)\n', T, model.Ns, model.R, rc.closed, rc.frozen, rc.zero_rate, rc.not_simulated);
if rc.frozen_by_process > 0
    fprintf('  %d reactions frozen by conditions.frozen_processes\n', rc.frozen_by_process);
end
if ~isempty(layer_databases)
    model.layer_species = D3RP_layer_database_species(model, conditions, layer_databases, T);
    fprintf('Layer databases: %s (defects), %s (reactions)\n', strjoin(local_labels(layer_databases.defect_names), ', '), strjoin(local_labels(layer_databases.rxns_names), ', '));
end
D3RP_report_diffusion(model, defects, conditions, T);
siteExclusion = D3RP_site_exclusion_setup(model, conditions, defects);
hasSiteExclusion = ~isempty(siteExclusion);
if hasSiteExclusion
    model.site_exclusion = siteExclusion;
    limited = '';
    for s = siteExclusion.site_types
        limited = [limited, sprintf(' type %d (%.3g cm-3)', s, conditions.num_sites(s))];
    end
    fprintf('Site exclusion on site%s: %s\n', limited, strjoin(model.names(siteExclusion.species), ', '));
end

[cbulk, E_ref, c_init_T_init, layer_bulk] = D3RP_initial_bulk(model, conditions, defects, rxns, T, conditions.init_mode, layer_databases);
hasLayers = ~isempty(layer_bulk);
if hasLayers
    layers = D3RP_layers(conditions);
    for k = 1:layers.count
        fprintf('Layer %d (%s, %.4g um, N_D - N_A = %.3e cm-3): EF = %.4f eV (Ec - EF = %.4f eV), n = %.3e cm-3\n', k, layers.names{k}, 1e4*layers.thickness_cm(k), layers.net_doping(k), layer_bulk.EF(k), model.bands.Ec - layer_bulk.EF(k), layer_bulk.c(model.ie, k));
    end
    fprintf('Reference (E_ref): layer %d at the back face\n', layers.reference);
else
    fprintf('Initial bulk: EF = %.4f eV (Ec - EF = %.4f eV), n = %.3e cm-3\n', E_ref, model.bands.Ec - E_ref, cbulk(model.ie));
end

% precipitates: immobile pseudo-species appended to the species list
hasPrecips = nargin > 3 && ~isempty(precips);
z0 = zeros(0, 1);
if hasPrecips
    precips_cells = precips_setup(precips, model, defects);
    precips_data = precips_at_T(precips_cells, precips, model, conditions, T);
    model = precips_attach(model, precips_cells, precips_data);
    z0 = zeros(numel(model.precips_index), 1);
    hasInit = isfield(conditions, 'precips_init_cells');
    if hasInit
        hasInit = ~isempty(conditions.precips_init_cells);
    end
    if hasInit
        z0 = conditions.precips_init_cells(:);
    end
    cbulk = [cbulk; z0];
    fprintf('Precipitates: %d size cells per node (%s)\n', numel(z0), strjoin({precips_cells.name}, ', '));
    if hasSiteExclusion
        % set up again for the full species list (precipitate cells use no sites)
        model.site_exclusion = D3RP_site_exclusion_setup(model, conditions, defects);
    end
end
setup.model = model;
setup.cbulk = cbulk;
setup.E_ref = E_ref;
setup.c_bulk_T_init = c_init_T_init;
setup.z0 = z0;
setup.has_precips = hasPrecips;
setup.layer_bulk = layer_bulk;
end


function labels = local_labels(names)
% the database names of the layers, '(problem)' for the problem's database
labels = names;
for k = 1:numel(labels)
    if isempty(labels{k})
        labels{k} = '(problem)';
    end
end
end
