function item_indices = D3RP_viewer_default_items(quantity_key, D3RP_sol, conditions, rates, max_items)
% Curves D3RP_results_viewer selects first for a quantity: the band edges
% and quasi-Fermi levels; the max_items largest concentrations, currents,
% fluxes or net reaction rates (largest magnitude at the last output time),
% and for currents also the total current.
item_names = D3RP_viewer_items(quantity_key, D3RP_sol, conditions, rates);
num_items = numel(item_names);
last_time = numel(D3RP_sol.t);
switch quantity_key
    case 'bands'
        item_indices = 1:num_items;
        return
    case 'currents'
        % the species and displacement currents; the total is added below
        candidates = 1:num_items - 1;
    otherwise
        candidates = 1:num_items;
end
if isempty(candidates)
    item_indices = [];
    return
end
[~, values] = D3RP_viewer_series(quantity_key, candidates, D3RP_sol, rates, last_time, 'x');
largest = max(abs(values), [], 1);
largest(~isfinite(largest)) = 0;
[sorted_values, order] = sort(largest, 'descend');
keep = order(sorted_values > 0);
keep = keep(1:min(max_items, numel(keep)));
item_indices = sort(candidates(keep));
if strcmp(quantity_key, 'currents')
    item_indices = [item_indices num_items];
end
end
