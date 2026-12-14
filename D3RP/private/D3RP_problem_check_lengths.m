function report = D3RP_problem_check_lengths(conditions, defects, report)
% Errors for per-carrier inputs, contact velocities, element totals and
% init_mu whose length does not fit carrier_names, fixed_element_names or
% the defect database (defects = [] skips init_mu).
perCarrierFields = {'carrier_kind', 'carrier_q', 'carrier_band_ref', 'carrier_dE', 'carrier_N_ratio', ...
    'carrier_site_index', 'carrier_degen', 'carrier_mstar_th', 'carrier_mu300', 'carrier_mu_Texp', ...
    'carrier_hop_D0', 'carrier_hop_Em', 'carrier_vsat_cm_s', 'carrier_vsat_beta'};
carriers = D3RP_problem_check_carrier_names(conditions);
numCarriers = numel(carriers);
for f = 1:numel(perCarrierFields)
    field = perCarrierFields{f};
    if ~isfield(conditions, field)
        continue
    end
    value = conditions.(field);
    count = numel(value);
    if ischar(value)
        count = 1;
    end
    if count ~= numCarriers
        report.errors{end+1} = sprintf('conditions.%s has %d entries but carrier_names has %d: give one entry per carrier, in the order of carrier_names', field, count, numCarriers);
    end
end
sides = {'left', 'right'};
for s = 1:2
    field = ['carrier_surface_velocity_', sides{s}, '_cm_s'];
    if ~isfield(conditions, field)
        continue
    end
    count = numel(D3RP_problem_check_values(conditions, field));
    if count ~= 1 && count ~= numCarriers
        report.errors{end+1} = sprintf('conditions.%s has %d entries: give one per carrier (%d) or one for all', field, count, numCarriers);
    end
end
names = {};
if isfield(conditions, 'fixed_element_names')
    names = conditions.fixed_element_names;
end
if ischar(names)
    names = {names};
end
totals = D3RP_problem_check_values(conditions, 'fixed_element_concs');
if isfield(conditions, 'fixed_element_concs') && numel(totals) ~= numel(names)
    report.errors{end+1} = sprintf('conditions.fixed_element_concs has %d entries but fixed_element_names has %d: give one total per element', numel(totals), numel(names));
end
layers = D3RP_problem_check_layers(conditions);
for k = 1:numel(layers)
    if ~isfield(layers{k}, 'fixed_element_concs')
        continue
    end
    count = numel(D3RP_problem_check_values(layers{k}, 'fixed_element_concs'));
    if count ~= 0 && count ~= numel(names)
        report.errors{end+1} = sprintf('conditions.layers(%d).fixed_element_concs has %d entries but fixed_element_names has %d: give one total per element', k, count, numel(names));
    end
end
hasInitMu = isstruct(defects) && isfield(conditions, 'init_mu');
if hasInitMu
    count = numel(D3RP_problem_check_values(conditions, 'init_mu'));
    if count ~= defects.num_elements
        report.errors{end+1} = sprintf('conditions.init_mu has %d entries but the defect database has %d elements: give one chemical potential per element (NaN or -Inf for an absent element)', count, defects.num_elements);
    end
end
end
