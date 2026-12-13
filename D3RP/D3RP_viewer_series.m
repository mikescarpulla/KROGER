function [x_um, values] = D3RP_viewer_series(quantity_key, item_indices, D3RP_sol, rates, time_index, x_axis)
% Positions and values of the selected curves of a quantity at one output
% time (columns in the order of item_indices; D3RP_viewer_items.m names
% them).
%   quantity_key  see D3RP_viewer_quantities.m
%   item_indices  indices into D3RP_viewer_items
%   rates         D3RP_reaction_rate_profiles output (only for 'rates' and
%                 'gross_rates')
%   time_index    output time (index into D3RP_sol.t)
%   x_axis        'x' (material coordinate, um; the original front surface
%                 is 0) or 'depth' (below the current front surface, um)
% Currents and fluxes are given at the faces between the nodes.  For
% 'leakage' (vs time) x_um holds the output times (s) instead of positions.
P = D3RP_sol.prof(time_index);
isDepth = strcmp(x_axis, 'depth');
x_nodes = P.x_um(:);
if isDepth
    x_nodes = P.depth_um(:);
end
x_faces = 0.5*(x_nodes(1:end-1) + x_nodes(2:end));
switch quantity_key
    case 'bands'
        % the other carriers in the order of D3RP_viewer_items (taken from the
        % first output time, so the columns are the same at every time)
        first_profile = D3RP_sol.prof(1);
        isElectronOrHole = all(first_profile.EF_carriers == first_profile.EFn(:), 1) | all(first_profile.EF_carriers == first_profile.EFp(:), 1);
        other_carriers = find(~isElectronOrHole);
        columns = [P.EC(:) P.EV(:) P.EFn(:) P.EFp(:) P.EF_carriers(:, other_carriers)];
        x_um = x_nodes;
        values = columns(:, item_indices);
    case 'species'
        x_um = x_nodes;
        values = P.C(:, item_indices);
    case 'families'
        x_um = x_nodes;
        values = P.Cfam(:, item_indices);
    case 'currents'
        columns = [P.J_species P.J_displacement(:) P.J_total(:)];
        x_um = x_faces;
        values = columns(:, item_indices);
    case 'fluxes'
        x_um = x_faces;
        values = P.flux(:, item_indices);
    case 'rates'
        x_um = x_nodes;
        values = rates.net{time_index}(:, item_indices);
    case 'gross_rates'
        x_um = x_nodes;
        values = rates.gross{time_index}(:, item_indices);
    case 'leakage'
        leakage = D3RP_sol.schottky_leakage;
        columns = [leakage.J(:) leakage.J_over(:) leakage.J_tunnel(:) leakage.J_closed_form(:)];
        x_um = leakage.t(:);
        values = columns(:, item_indices);
    otherwise
        error('D3RP_viewer_series: unknown quantity %s', quantity_key)
end
end
