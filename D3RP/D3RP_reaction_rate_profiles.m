function rates = D3RP_reaction_rate_profiles(D3RP_sol, conditions, defects, rxns)
% Net rate (forward minus backward, cm^-3 s^-1) of every reaction of the
% kinetic network at every node and output time of a KROGER.D3RP1D or
% KROGER.D3RP1D_TD run, from its stored concentrations, with the rate
% constants and the carrier degeneracy corrections the solver uses
% (core/kinetic_network.m, core/kinetic_reaction_rates.m).  Precipitate
% growth and dissolution are not included.
% Near equilibrium a net rate is the small difference of large forward and
% backward rates; net rates below 1e-12 of the gross rate (forward +
% backward) are below the round-off of the stored concentrations (about
% 1e-14 of it) and are set to 0.
%   D3RP_sol, conditions, defects, rxns  the run and its inputs
%   rates.names   1 x R reaction labels
%   rates.net     1 x nt cell array: J_k x R net rates at the nodes of
%                 output time k
%   rates.gross   the same for the gross rates (forward + backward)
model = kinetic_network(defects, conditions, conditions.T_anneal, rxns);
num_species = model.Ns;
icar = model.icar;
tiny = 1e-300;
resolvable_fraction = 1e-12;
num_times = numel(D3RP_sol.prof);
rates.names = model.rx.label;
rates.net = cell(1, num_times);
rates.gross = cell(1, num_times);
% position-dependent bands of a layered wafer (D3RP_band_profile.m)
hasLayerBands = ~isempty(D3RP_layer_band_inputs(conditions));
kT = conditions.kB*conditions.T_anneal;
for k = 1:num_times
    c = D3RP_sol.prof(k).C(:, 1:num_species)';
    lnc = log(max(c, tiny));
    node_model = model;
    if hasLayerBands
        mesh = D3RP_mesh_from_nodes(D3RP_sol.prof(k).x_um'*1e-4, conditions);
        node_model = D3RP_attach_band_profile(model, conditions, mesh);
    end
    degeneracy = carrier_degeneracy(lnc(icar, :) - D3RP_node_lnN(node_model, icar), model.car_is_band, model.car_degen, conditions);
    [forward_rate, backward_rate, net_rate] = kinetic_reaction_rates(model.rx, c, lnc, degeneracy);
    if hasLayerBands
        % the backward rates follow the local bands (D3RP_assemble.m)
        backward_rate = backward_rate.*exp(model.rx.S'*D3RP_node_shift(node_model, kT));
        net_rate = forward_rate - backward_rate;
    end
    gross_rate = forward_rate + backward_rate;
    net_rate(abs(net_rate) <= resolvable_fraction*gross_rate) = 0;
    rates.net{k} = net_rate';
    rates.gross{k} = gross_rate';
end
end
