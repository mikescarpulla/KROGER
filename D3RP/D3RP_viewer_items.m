function item_names = D3RP_viewer_items(quantity_key, D3RP_sol, conditions, rates)
% Names of the curves that D3RP_results_viewer can draw for a quantity
% (D3RP_viewer_quantities.m), in the column order of D3RP_viewer_series.
%   quantity_key  'bands', 'species', 'families', 'currents', 'fluxes',
%                 'rates', 'gross_rates', 'leakage', 'interface_charge' or
%                 'interface_barrier'
%   D3RP_sol      result of KROGER.D3RP1D or KROGER.D3RP1D_TD
%   conditions    the conditions of that run (carrier names)
%   rates         D3RP_reaction_rate_profiles output ([] if not computed)
first_profile = D3RP_sol.prof(1);
switch quantity_key
    case 'bands'
        item_names = {'E_C (conduction band edge)', 'E_V (valence band edge)', 'E_{Fn} (electron quasi-Fermi level)', 'E_{Fp} (hole quasi-Fermi level)'};
        % carriers besides the band electrons and holes (E_Fn and E_Fp are
        % the quasi-Fermi levels of those two), e.g. self-trapped holes
        num_carriers = size(first_profile.EF_carriers, 2);
        isElectronOrHole = all(first_profile.EF_carriers == first_profile.EFn(:), 1) | all(first_profile.EF_carriers == first_profile.EFp(:), 1);
        other_carriers = find(~isElectronOrHole);
        carrier_names = cell(1, num_carriers);
        for k = 1:num_carriers
            carrier_names{k} = sprintf('carrier %d', k);
        end
        hasNames = isfield(conditions, 'carrier_names') && numel(conditions.carrier_names) == num_carriers;
        if hasNames
            carrier_names = conditions.carrier_names(:)';
        end
        for k = other_carriers
            item_names{end+1} = ['quasi-Fermi level of ' carrier_names{k}];
        end
    case 'species'
        item_names = D3RP_sol.names(:)';
    case 'families'
        item_names = D3RP_sol.fam_names(:)';
    case 'currents'
        item_names = {};
        hasCurrents = isfield(first_profile, 'J_species');
        if hasCurrents
            item_names = [D3RP_sol.names(:)', {'displacement current'}];
            hasTunneling = isfield(first_profile, 'J_tunneling');
            if hasTunneling
                item_names{end+1} = 'tunneling current (electrons from the metal, coupled)';
            end
            item_names{end+1} = 'total current';
        end
    case 'fluxes'
        item_names = {};
        hasFluxes = isfield(first_profile, 'flux');
        if hasFluxes
            item_names = D3RP_sol.names(:)';
        end
    case {'rates', 'gross_rates'}
        item_names = {};
        if ~isempty(rates)
            item_names = rates.names(:)';
        end
    case 'leakage'
        item_names = {};
        hasLeakage = isfield(D3RP_sol, 'schottky_leakage');
        if hasLeakage
            item_names = {'thermionic + WKB tunneling (computed barrier, post-processed)', 'over the barrier (thermionic, post-processed)', 'through the barrier (tunneling, post-processed)', 'field emission (from below the metal Fermi level, post-processed)', 'closed form (surface field): Li-Jena-Xing TE-TFE, Murphy-Good FE above its limit', 'Murphy-Good field emission alone (surface field)'};
            hasCoupled = isfield(D3RP_sol, 'currents') && isfield(D3RP_sol.currents, 'J_tunneling');
            if hasCoupled
                item_names{end+1} = 'tunneling coupled in the solver (net, electrons from the metal)';
            end
        end
    case 'interface_charge'
        item_names = {};
        hasStates = isfield(D3RP_sol, 'interface_states') && ~isempty(D3RP_sol.interface_states);
        if hasStates
            states = D3RP_sol.interface_states;
            for k = 1:numel(states.names)
                item_names{k} = sprintf('%s (x = %.4g um)', states.names{k}, states.x_um(k));
            end
            item_names{end+1} = 'all interface states';
        end
    case 'interface_barrier'
        item_names = {};
        hasStates = isfield(D3RP_sol, 'interface_states') && ~isempty(D3RP_sol.interface_states);
        if hasStates && any(isfinite(D3RP_sol.interface_states.barrier_eV))
            item_names = {'barrier at the left contact (moves with the trapped charge behind an interfacial layer)'};
        end
    otherwise
        error('D3RP_viewer_items: unknown quantity %s', quantity_key)
end
end
