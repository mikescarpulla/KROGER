function laws = D3RP_conservation_laws(model, mesh, bcL, bcR)
% Combinations of species conserved by every reaction, for the steady state
% solver (D3RP_steady_state.m): the left null space of the stoichiometry
% model.rx.S in reduced row echelon form over the species ordered as
%   1. mobile species with a surface boundary condition: their combinations
%      are not conserved (dropped)
%   2. other mobile species: global laws, the amount in the wafer
%      sum_j V_j sum_i l_i c_ij
%   3. immobile species (D_depth = 0): laws at every node.
% Returns a struct: weights (laws x Ns), pivot (the species whose row each
% law replaces), is_global, node (the node whose pivot row a global law
% replaces; set by D3RP_steady_state.m), names (one line per law) and active
% (laws x J: a node law is off at a boundary node where one of its species
% has a surface boundary condition).
% pyKROGER: pykroger.d3rp.steady_state.conservation_laws
Ns = model.Ns;
S = full(model.rx.S);
S = S(1:Ns, :);
mobile = model.D_depth(:)' > 0;
surface = bcL.type(:)' ~= 0;
if ~mesh.symmetric
    surface = surface | (bcR.type(:)' ~= 0);
end
exchanged = find(mobile & surface);
closed = find(mobile & ~surface);
immobile = find(~mobile);
order = [exchanged, closed, immobile];
if size(S, 2) == 0
    basis = eye(Ns);
else
    [R, pivots] = D3RP_row_echelon_form(S(order, :)');
    free = setdiff(1:Ns, pivots);
    basis = zeros(numel(free), Ns);
    for k = 1:numel(free)
        basis(k, free(k)) = 1;
        for r = 1:numel(pivots)
            basis(k, pivots(r)) = -R(r, free(k));
        end
    end
end
weights = zeros(0, Ns);
pivot = zeros(1, 0);
isGlobal = false(1, 0);
if size(basis, 1) > 0
    [L, lawPivots] = D3RP_row_echelon_form(basis);
    L = L(1:numel(lawPivots), :);
    keep = lawPivots > numel(exchanged);
    L = L(keep, :);
    lawPivots = lawPivots(keep);
    weights = zeros(size(L, 1), Ns);
    weights(:, order) = L;
    pivot = order(lawPivots);
    isGlobal = lawPivots <= numel(exchanged) + numel(closed);
end
J = mesh.J;
nLaws = size(weights, 1);
active = true(nLaws, J);
inLaw = weights ~= 0;
active(:, 1) = ~any(inLaw & repmat(bcL.type(:)' ~= 0, nLaws, 1), 2);
if ~mesh.symmetric
    active(:, J) = ~any(inLaw & repmat(bcR.type(:)' ~= 0, nLaws, 1), 2);
end
active(isGlobal, :) = false;
if isfield(model, 'insulator') && ~isempty(model.insulator)
    % an insulator node holds no species (its rows hold c = 0)
    active(:, model.insulator.nodes) = false;
end
hasDatabases = isfield(model, 'band_profile') && ~isempty(model.band_profile) && isfield(model.band_profile, 'species_absent');
if hasDatabases
    % a law whose species are all absent at a node (D3RP_layer_database_resolve.m)
    for k = 1:nLaws
        members = find(inLaw(k, :));
        active(k, all(model.band_profile.species_absent(members, :), 1)) = false;
    end
end
names = cell(1, nLaws);
for k = 1:nLaws
    species = find(weights(k, :));
    terms = cell(1, numel(species));
    for m = 1:numel(species)
        i = species(m);
        if weights(k, i) == 1
            terms{m} = model.names{i};
        else
            terms{m} = sprintf('%g %s', weights(k, i), model.names{i});
        end
    end
    names{k} = strjoin(terms, ' + ');
    if isGlobal(k)
        names{k} = [names{k}, ' (in the wafer)'];
    end
end
laws = struct('weights', weights, 'pivot', pivot, 'is_global', isGlobal, 'node', ones(1, nLaws), 'active', active);
laws.names = names;
end
