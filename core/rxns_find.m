function idx = rxns_find(rxns, pattern, field)
% Indices of reactions whose name (or another cellstr field, e.g.
% 'rxn_category') matches the regular expression pattern.
%   idx = rxns_find(rxns, 'V_\{Ga2\}\^\{-3\}');
%   idx = rxns_find(rxns, '^frenkel$', 'rxn_category');
% Works on a reaction list from rxns_new (field 'name' /
% 'category') or on an rxns database (field 'rxn_names' / 'rxn_category').
if nargin < 3
    field = 'rxn_names';
end
isList = isfield(rxns, 'name') && ~isfield(rxns, 'rxn_names');
if isList
    isName = strcmp(field, 'rxn_names');
    isCat = strcmp(field, 'rxn_category');
    if isName
        field = 'name';
    elseif isCat
        field = 'category';
    end
end
list = rxns.(field);
hit = ~cellfun(@isempty, regexp(list, pattern, 'once'));
idx = find(hit(:));
end
