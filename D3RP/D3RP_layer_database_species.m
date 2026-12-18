function layer_values = D3RP_layer_database_species(model, conditions, info, T)
% The values of the species of the model in each layer (columns, one per
% layer) when the layers name their own databases
% (D3RP_layer_database_resolve.m):
%   present    Ns x n, the layer's defect database has the species (the
%              carriers are present in every layer)
%   dg, dlnN   Ns x n, its g and ln N at T minus those of the model (0 where
%              absent)
%   D_depth    Ns x n, its diffusion coefficient along the depth (the
%              model's for the species the model holds in place)
%   rxn_active R x n, the layer's reaction database lists the reaction and
%              all of its species are present
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (layer_species).
n = numel(info.defect_names);
Ns = model.Ns;
present = false(Ns, n);
dg = zeros(Ns, n);
dlnN = zeros(Ns, n);
D_depth = repmat(model.D_depth(:), 1, n);
isCarrier = model.carrier(:) ~= 0;
present(isCarrier, :) = true;
species = cell(1, numel(info.database_names));
for m = 1:numel(info.database_names)
    database = info.databases{m};
    species{m} = kinetic_species(database, D3RP_layer_database_species_conditions(conditions, database), T);
end
for k = 1:n
    m = find(strcmp(info.database_names, info.defect_names{k}), 1);
    layer_species_list = species{m};
    for i = 1:numel(layer_species_list.names)
        j = find(strcmp(model.names, layer_species_list.names{i}), 1);
        if isempty(j)
            continue
        end
        if isCarrier(j)
            continue
        end
        present(j, k) = true;
        dg(j, k) = layer_species_list.g(i) - model.g(j);
        dlnN(j, k) = layer_species_list.lnN(i) - model.lnN(j);
        if model.D_depth(j) ~= 0
            D_depth(j, k) = layer_species_list.D_depth(i);
        end
    end
end
R = model.R;
rxn_active = false(R, n);
involved = (model.rx.Mf ~= 0) | (model.rx.Mb ~= 0);
for k = 1:n
    m = find(strcmp(info.reaction_set_names, info.rxns_names{k}), 1);
    listed = info.reaction_set_rxn_names{m};
    for r = 1:R
        if any(strcmp(listed, model.rx.label{r}))
            rxn_active(r, k) = all(present(full(involved(r, :)), k));
        end
    end
end
layer_values.present = present;
layer_values.dg = dg;
layer_values.dlnN = dlnN;
layer_values.D_depth = D_depth;
layer_values.rxn_active = rxn_active;
end
