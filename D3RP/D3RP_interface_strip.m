function conditions = D3RP_interface_strip(conditions)
% Removes what an earlier D3RP_interface_conditions.m added: the entries of
% conditions.interface_defects and conditions.interfaces that carry
% from_interface, heterojunction_thermionic_boundaries and
% layer_interfaces_resolved.
lists = {'interface_defects', 'interfaces'};
for m = 1:numel(lists)
    if ~isfield(conditions, lists{m})
        continue
    end
    entries = D3RP_interface_list(conditions.(lists{m}));
    kept = {};
    for k = 1:numel(entries)
        isAdded = isfield(entries{k}, 'from_interface') && ~isempty(entries{k}.from_interface);
        if ~isAdded
            kept{end + 1} = entries{k};
        end
    end
    if isempty(kept)
        conditions = rmfield(conditions, lists{m});
    elseif numel(kept) < numel(entries)
        conditions.(lists{m}) = kept;
    end
end
added = {'heterojunction_thermionic_boundaries', 'layer_interfaces_resolved'};
for m = 1:numel(added)
    if isfield(conditions, added{m})
        conditions = rmfield(conditions, added{m});
    end
end
end
