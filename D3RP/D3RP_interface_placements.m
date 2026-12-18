function placements = D3RP_interface_placements(conditions)
% The placed interfaces of conditions.layer_interfaces: a struct array with
% interface (the name) and boundary (the number of layers in front of it: 0
% the front contact, n the back face).  Each entry of
% conditions.layer_interfaces gives interface (the interface name) and
% location: 'left' (the front contact), 'right' (the back face) or
% {front layer name, back layer name} (two neighbouring layers).
source = D3RP_interface_list(conditions.layers);
count = numel(source);
layer_names = cell(1, count);
for k = 1:count
    layer_names{k} = sprintf('layer %d', k);
    if isfield(source{k}, 'name') && ~isempty(source{k}.name)
        layer_names{k} = char(source{k}.name);
    end
end
entries = D3RP_interface_list(conditions.layer_interfaces);
placements = struct('interface', {}, 'boundary', {});
for m = 1:numel(entries)
    entry = entries{m};
    if ~isfield(entry, 'interface') || isempty(entry.interface)
        error('conditions.layer_interfaces(%d) needs interface (the interface name)', m)
    end
    location = [];
    if isfield(entry, 'location')
        location = entry.location;
    end
    isSide = ischar(location) && any(strcmpi(strtrim(location), {'left', 'right'}));
    if isSide && strcmpi(strtrim(location), 'left')
        boundary = 0;
    elseif isSide
        boundary = count;
    else
        pair = {};
        if iscell(location) || isstring(location)
            pair = cellstr(location);
        end
        if numel(pair) ~= 2
            error('conditions.layer_interfaces(%d).location must be ''left'', ''right'' or a pair {front layer name, back layer name}', m)
        end
        front = find(strcmp(layer_names, pair{1}), 1);
        back = find(strcmp(layer_names, pair{2}), 1);
        if isempty(front) || isempty(back)
            missing = pair{1};
            if ~isempty(front)
                missing = pair{2};
            end
            error('conditions.layer_interfaces(%d): there is no layer named %s (the layers are %s)', m, missing, strjoin(layer_names, ', '))
        end
        if back ~= front + 1
            error('conditions.layer_interfaces(%d): the layers %s and %s are not neighbours in that order', m, pair{1}, pair{2})
        end
        boundary = front;
    end
    taken = find([placements.boundary] == boundary, 1);
    if ~isempty(taken)
        error('conditions.layer_interfaces(%d): that boundary already has the interface %s', m, placements(taken).interface)
    end
    placements(end + 1) = struct('interface', char(entry.interface), 'boundary', boundary);
end
end
