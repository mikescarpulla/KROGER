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
% 'leakage', 'interface_charge' and 'interface_barrier' (vs time) x_um holds
% the output times (s) instead of positions.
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
        columns = [P.J_species P.J_displacement(:)];
        if isfield(P, 'J_tunneling')
            columns = [columns P.J_tunneling(:)];
        end
        columns = [columns P.J_total(:)];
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
        % runs saved before field emission was split out have no J_FE or J_closed_form_FE
        J_FE = nan(numel(leakage.t), 1);
        if isfield(leakage, 'J_FE')
            J_FE = leakage.J_FE(:);
        end
        J_closed_form_FE = nan(numel(leakage.t), 1);
        if isfield(leakage, 'J_closed_form_FE')
            J_closed_form_FE = leakage.J_closed_form_FE(:);
        end
        columns = [leakage.J(:) leakage.J_over(:) leakage.J_tunnel(:) J_FE leakage.J_closed_form(:) J_closed_form_FE];
        hasCoupled = isfield(D3RP_sol, 'currents') && isfield(D3RP_sol.currents, 'J_tunneling');
        if hasCoupled
            % the solver's net tunneling current at the output times, with the
            % sign of the post-processed leakage (electrons from the metal > 0)
            coupled = nan(numel(leakage.t), 1);
            step_times = D3RP_sol.currents.t(:);
            for k = 1:numel(leakage.t)
                [gap, j] = min(abs(step_times - leakage.t(k)));
                isStep = leakage.t(k) > 0 && gap <= 1e-9*leakage.t(k);
                if isStep
                    coupled(k) = -D3RP_sol.currents.J_tunneling(j);
                end
            end
            columns = [columns coupled];
        end
        x_um = leakage.t(:);
        values = columns(:, item_indices);
    case 'interface_charge'
        charge = D3RP_sol.interface_states.charge_C_cm2;
        columns = [charge' sum(charge, 1)'];
        x_um = D3RP_sol.t(:);
        values = columns(:, item_indices);
    case 'interface_barrier'
        x_um = D3RP_sol.t(:);
        values = D3RP_sol.interface_states.barrier_eV(:);
        values = values(:, item_indices);
    otherwise
        error('D3RP_viewer_series: unknown quantity %s', quantity_key)
end
end
