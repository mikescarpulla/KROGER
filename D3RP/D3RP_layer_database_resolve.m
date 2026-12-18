function [defects, rxns, layer_databases] = D3RP_layer_database_resolve(conditions, defects, rxns)
% The databases of a run when the layers of a 1D wafer name their own
% (conditions.layers(k).defect_database and .reaction_database, names in a
% set of databases, D3RP_layer_database_set.m; a layer that names none uses
% the problem's database, the name ''):
%   defects          the union defect database
%   rxns             the union reaction database, loaded against it
%   layer_databases  what each layer uses: defect_names and rxns_names
%                    (1 x n, the names of each layer's databases),
%                    database_names and databases (each defect database of
%                    the set the layers use), reaction_set_names and
%                    reaction_set_rxn_names (the reactions of each reaction
%                    database) and own_rxns (struct array: each pair of a
%                    layer's databases with its reactions loaded against its
%                    own defect database, for the bulk state of the layer)
% Without a set of databases the databases come back as given and
% layer_databases is [].
% How the layers share one model:
% * The species are the union by name over the layers' defect databases:
%   the database of the reference layer (the last semiconductor layer, at
%   the back face) first, then the defects that only other layers have.  A
%   defect in several databases must have the same charge states in each;
%   every database must have the same elements, in the same order (the
%   element chemical potentials are common to the wafer).
% * Where a layer's database gives a species another formation energy,
%   degeneracy or site prefactor, the difference goes into the position-
%   dependent shifts of the model (shift_g, shift_lnN,
%   D3RP_band_profile.m), so detailed balance holds at every node with each
%   layer's own values.  Each database's formation energies are referenced
%   to its own material's valence-band maximum.
% * A species that a layer's database does not have is absent there: its
%   concentration is held at zero at the nodes of that layer and no flux of
%   it crosses a face that touches such a node.
% * A species whose diffusion differs between layers diffuses with each
%   layer's coefficient; a face between two nodes with different values
%   uses their harmonic mean (D3RP_layer_database_face_diffusion.m).
% * The reactions are the union by name over the layers' reaction
%   databases, each active only at the nodes of the layers whose reaction
%   database lists it and where all of its species are present.  A reaction
%   in several databases must have the same species and parameters in each.
% * Each layer's bulk state (the start of a layered run) is computed with
%   its own databases (D3RP_initial_bulk.m).
% The carrier, lattice and site fields are those of the run conditions in
% every layer.  Contacts and interfaces between layers keep the problem's
% conditions.
% Python twin: pyKROGER/src/pykroger/d3rp/layer_databases.py (resolve_layer_databases).
layer_databases = [];
if ~D3RP_is_layer_database_set(defects)
    if D3RP_layers_name_databases(conditions)
        error('the layers name their own databases (conditions.layers defect_database, reaction_database): pass the set of databases they name (D3RP_layer_database_set.m) as the defects and the rxns')
    end
    return
end
hasLayers = isfield(conditions, 'layers') && ~isempty(conditions.layers);
if ~hasLayers
    error('layer databases need conditions.layers')
end
database_set = defects;
reaction_set = database_set;
if D3RP_is_layer_database_set(rxns)
    reaction_set = rxns;
end
[defect_names, rxns_names] = D3RP_layer_database_names(conditions);
for k = 1:numel(defect_names)
    if ~any(strcmp(database_set.defect_names, defect_names{k}))
        error('layer databases: the defect database %s named by a layer is not in the set of databases', local_label(defect_names{k}, 'of the problem'))
    end
    if ~any(strcmp(reaction_set.reaction_names, rxns_names{k}))
        error('layer databases: the reaction database %s named by a layer is not in the set of databases', local_label(rxns_names{k}, 'of the problem'))
    end
end
reference = local_reference_layer(conditions);
others = [1:reference-1, reference+1:numel(defect_names)];
defect_order = local_unique_stable([defect_names(reference), defect_names(others)]);
rxns_order = local_unique_stable([rxns_names(reference), rxns_names(others)]);
databases = cell(1, numel(defect_order));
for m = 1:numel(defect_order)
    databases{m} = database_set.defect_databases{find(strcmp(database_set.defect_names, defect_order{m}), 1)};
end
defects = local_union_defects(databases, defect_order);
loaded = cell(1, numel(rxns_order));
reaction_set_rxn_names = cell(1, numel(rxns_order));
for m = 1:numel(rxns_order)
    raw = reaction_set.reaction_databases{find(strcmp(reaction_set.reaction_names, rxns_order{m}), 1)};
    loaded{m} = rxns_load(raw, defects, conditions);
    reaction_set_rxn_names{m} = reshape(loaded{m}.rxn_names, 1, []);
end
rxns = local_union_rxns(loaded, rxns_order, defects, conditions);
own_rxns = struct('defect_name', {}, 'reaction_name', {}, 'rxns', {});
for k = 1:numel(defect_names)
    isKnown = false;
    for p = 1:numel(own_rxns)
        isKnown = isKnown || (strcmp(own_rxns(p).defect_name, defect_names{k}) && strcmp(own_rxns(p).reaction_name, rxns_names{k}));
    end
    if isKnown
        continue
    end
    database = databases{find(strcmp(defect_order, defect_names{k}), 1)};
    raw = reaction_set.reaction_databases{find(strcmp(reaction_set.reaction_names, rxns_names{k}), 1)};
    own_rxns(end + 1).defect_name = defect_names{k};
    own_rxns(end).reaction_name = rxns_names{k};
    own_rxns(end).rxns = rxns_load(raw, database, conditions);
end
layer_databases.defect_names = defect_names;
layer_databases.rxns_names = rxns_names;
layer_databases.database_names = defect_order;
layer_databases.databases = databases;
layer_databases.reaction_set_names = rxns_order;
layer_databases.reaction_set_rxn_names = reaction_set_rxn_names;
layer_databases.own_rxns = own_rxns;
end


function label = local_label(name, empty_label)
label = name;
if isempty(name)
    label = empty_label;
end
end


function out = local_unique_stable(names)
out = {};
for k = 1:numel(names)
    if ~any(strcmp(out, names{k}))
        out{end + 1} = names{k};
    end
end
end


function reference = local_reference_layer(conditions)
% the last layer that is not an insulator
layer_info = D3RP_layers(conditions);
semiconductor = find(~layer_info.insulator);
reference = layer_info.count;
if ~isempty(semiconductor)
    reference = semiconductor(end);
end
end


function union = local_union_defects(databases, order)
% the union by defect name, in the order of the databases (the reference
% first): each database's defects that the ones before do not have
union = databases{1};
for m = 2:numel(databases)
    database = databases{m};
    isSame = isequal(reshape(database.element_names, 1, []), reshape(union.element_names, 1, []));
    if ~isSame
        error('layer databases: the defect database %s has the elements %s, not %s: every layer database needs the same elements, in the same order (the element chemical potentials are common)', local_label(order{m}, 'of the problem'), strjoin(database.element_names, ', '), strjoin(union.element_names, ', '))
    end
    new = [];
    for k = 1:numel(database.defect_names)
        i = find(strcmp(union.defect_names, database.defect_names{k}), 1);
        if isempty(i)
            new(end + 1) = k;
            continue
        end
        mine = union.cs_names(union.cs_indices_lo(i):union.cs_indices_hi(i));
        theirs = database.cs_names(database.cs_indices_lo(k):database.cs_indices_hi(k));
        if ~isequal(reshape(mine, 1, []), reshape(theirs, 1, []))
            error('layer databases: the defect %s has the charge states %s in %s and %s in another layer database; a defect needs the same charge states in each database', database.defect_names{k}, strjoin(theirs, ', '), local_label(order{m}, 'the problem database'), strjoin(mine, ', '))
        end
    end
    if ~isempty(new)
        union = local_concatenate_defects(union, defects_db_select(database, new));
    end
end
end


function out = local_concatenate_defects(a, b)
% database a followed by the defects of database b (the same elements)
out = a;
fields = fieldnames(a);
for k = 1:numel(fields)
    field = fields{k};
    if any(strcmp(field, {'cs_indices_lo', 'cs_indices_hi'}))
        continue
    end
    value = a.(field);
    isPerState = strncmp(field, 'cs_', 3) && size(value, 1) == a.num_cs;
    isPerDefect = strncmp(field, 'defect', 6) && size(value, 1) == a.num_defects;
    if ~(isPerState || isPerDefect)
        continue
    end
    if ~isfield(b, field)
        error('layer databases: the field %s is missing from a defect database', field)
    end
    other = b.(field);
    width = max(size(value, 2), size(other, 2));
    out.(field) = [local_pad(value, width); local_pad(other, width)];
end
counts = [a.cs_indices_hi - a.cs_indices_lo + 1; b.cs_indices_hi - b.cs_indices_lo + 1];
out.cs_indices_lo = cumsum([1; counts(1:end-1)]);
out.cs_indices_hi = out.cs_indices_lo + counts - 1;
out.num_defects = a.num_defects + b.num_defects;
out.num_cs = a.num_cs + b.num_cs;
end


function value = local_pad(value, width)
% more columns: '' for cells, 0 (false) otherwise
extra = width - size(value, 2);
if extra <= 0
    return
end
if iscell(value)
    value = [value, repmat({''}, size(value, 1), extra)];
else
    value = [value, zeros(size(value, 1), extra, class(value))];
end
end


function union = local_union_rxns(loaded, order, defects, conditions)
% the union by reaction name, in the order of the databases (the reference
% first), loaded against the union defect database
union = loaded{1};
for m = 2:numel(loaded)
    rxns = loaded{m};
    keep = [];
    for r = 1:rxns.num_rxns
        i = find(strcmp(union.rxn_names, rxns.rxn_names{r}), 1);
        if isempty(i)
            keep(end + 1) = r;
            continue
        end
        if ~local_same_reaction(union, i, rxns, r)
            error('layer databases: the reaction %s differs between %s and another layer reaction database; a reaction in several databases needs the same species and parameters in each (give it another name in one of them)', rxns.rxn_names{r}, local_label(order{m}, 'the problem'))
        end
    end
    if ~isempty(keep)
        union = local_concatenate_rxns(union, rxns, keep, defects, conditions);
    end
end
end


function isSame = local_same_reaction(a, i, b, r)
fields = {'rate_type', 'E_activation', 'k0', 'sigma', 'capture_radius', 'coulomb_flag', 'kb_mode', 'kb_k0', 'delta_G', 'open_rxns', 'frozen_rxns'};
isSame = true;
for k = 1:numel(fields)
    field = fields{k};
    hasA = isfield(a, field);
    if hasA ~= isfield(b, field)
        isSame = false;
        return
    end
    if ~hasA
        continue
    end
    va = a.(field);
    vb = b.(field);
    if iscell(va)
        va = va{i};
        vb = vb{r};
    else
        va = va(i);
        vb = vb(r);
    end
    if ischar(va) || ischar(vb)
        isSame = isSame && strcmp(char(va), char(vb));
    else
        isSame = isSame && (double(va) == double(vb) || (isnan(double(va)) && isnan(double(vb))));
    end
end
isSame = isSame && isequal(local_side(a.reactant_names(i, :), a.r_stoich(i, :)), local_side(b.reactant_names(r, :), b.r_stoich(r, :)));
isSame = isSame && isequal(local_side(a.product_names(i, :), a.p_stoich(i, :)), local_side(b.product_names(r, :), b.p_stoich(r, :)));
end


function side = local_side(names, stoich)
% the species and coefficients of one side, sorted by name
isUsed = ~cellfun(@isempty, names);
[sorted, order] = sort(names(isUsed));
coefficients = stoich(isUsed);
side = {sorted, coefficients(order)};
end


function out = local_concatenate_rxns(a, b, rows, defects, conditions)
% the reactions of a followed by the reactions rows of b, loaded again
% against the union defect database (the species indices follow the names)
out = a;
fields = fieldnames(a);
for k = 1:numel(fields)
    field = fields{k};
    if any(strcmp(field, {'reactants', 'products', 'num_rxns'}))
        continue
    end
    value = a.(field);
    if size(value, 1) ~= a.num_rxns || ~isfield(b, field) || ischar(value)
        continue
    end
    other = b.(field);
    other = other(rows, :);
    width = max(size(value, 2), size(other, 2));
    out.(field) = [local_pad(value, width); local_pad(other, width)];
end
out = rmfield(out, intersect(fieldnames(out), {'reactants', 'products'}));
out.num_rxns = a.num_rxns + numel(rows);
out = rxns_load(out, defects, conditions);
end
