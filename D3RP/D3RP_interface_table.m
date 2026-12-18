function [names, items] = D3RP_interface_table(interfaces)
% The names and the interfaces of a set of interfaces: a cell array or
% struct array of interfaces (D3RP_interface_load.m), one interface, or a
% struct with one interface per field.  Each interface is known by its name
% (interface.name), which conditions.layer_interfaces names.
names = {};
items = {};
if isempty(interfaces)
    return
end
isOne = isstruct(interfaces) && isscalar(interfaces) && isfield(interfaces, 'name') && isfield(interfaces, 'materials');
if isOne
    items = {interfaces};
elseif isstruct(interfaces) && isscalar(interfaces)
    keys = fieldnames(interfaces);
    items = cell(1, numel(keys));
    for k = 1:numel(keys)
        items{k} = interfaces.(keys{k});
    end
elseif isstruct(interfaces) || iscell(interfaces)
    items = D3RP_interface_list(interfaces);
else
    error('interfaces: give a cell array of interfaces, one interface, or a struct with one interface per field')
end
names = cell(1, numel(items));
for k = 1:numel(items)
    if ~isfield(items{k}, 'name') || isempty(items{k}.name)
        error('interfaces: every interface needs a name (interface.name)')
    end
    names{k} = char(items{k}.name);
    if any(strcmp(names(1:k-1), names{k}))
        error('interfaces: two interfaces are named %s', names{k})
    end
end
end
