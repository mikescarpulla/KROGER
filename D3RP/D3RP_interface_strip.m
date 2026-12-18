function conditions = D3RP_interface_strip(conditions)
% Removes what an earlier D3RP_interface_conditions.m added: the entries of
% conditions.interface_defects and conditions.interfaces that carry
% from_interface, heterojunction_thermionic_boundaries and
% layer_interfaces_resolved, and the contact transport it wrote: the fields
% listed in contact_transport_fields_added are removed and the thermionic
% switch gets back its earlier value (contact_transport_switch_before).
% pyKROGER: pykroger.d3rp.interface_files._strip and
% pykroger.d3rp.material_files.strip_contact_transport.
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
if isfield(conditions, 'contact_transport_fields_added')
    transportAdded = conditions.contact_transport_fields_added;
    if ischar(transportAdded)
        transportAdded = {transportAdded};
    end
    added = [added, reshape(transportAdded, 1, []), {'contact_transport_fields_added'}];
end
for m = 1:numel(added)
    if isfield(conditions, added{m})
        conditions = rmfield(conditions, added{m});
    end
end
if isfield(conditions, 'contact_transport_switch_before')
    conditions.schottky_thermionic_emission_contact = conditions.contact_transport_switch_before;
    conditions = rmfield(conditions, 'contact_transport_switch_before');
end
end
