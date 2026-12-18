function interface = D3RP_interface_check_fields(interface, where)
% Checks the fields of an interface (D3RP_interface_fields.m) and returns it
% with materials as a 1 x 2 cell array of names.
fields = D3RP_interface_fields();
names = fieldnames(interface);
unknown = names(~ismember(names, fields.interface));
if numel(unknown) == 1
    error('%s: %s is not a field of an interface (the fields are %s; there is no band offset field: the offset comes from the electron affinities of the materials and the dipoles)', where, unknown{1}, strjoin(fields.interface, ', '))
elseif ~isempty(unknown)
    error('%s: %s are not fields of an interface (the fields are %s; there is no band offset field: the offset comes from the electron affinities of the materials and the dipoles)', where, strjoin(unknown', ', '), strjoin(fields.interface, ', '))
end
if ~isfield(interface, 'name') || isempty(interface.name)
    error('%s: an interface needs a name', where)
end
pair = {};
if isfield(interface, 'materials')
    pair = interface.materials;
end
if ischar(pair)
    pair = {pair};
end
if isstring(pair)
    pair = cellstr(pair);
end
isPair = iscell(pair) && numel(pair) == 2 && all(cellfun(@ischar, pair)) && all(~cellfun(@isempty, pair));
if ~isPair
    error('%s: materials must be a pair {front side, back side} of names', where)
end
interface.materials = reshape(pair, 1, []);
dipoles = {};
if isfield(interface, 'dipoles')
    dipoles = D3RP_interface_list(interface.dipoles);
end
for m = 1:numel(dipoles)
    dipole = dipoles{m};
    bad = setdiff(fieldnames(dipole), fields.dipole);
    if ~isempty(bad)
        error('%s: dipoles(%d): %s is not a dipole field (the fields are %s; the number of dipoles and their length are separate inputs)', where, m, strjoin(reshape(bad, 1, []), ', '), strjoin(fields.dipole, ', '))
    end
    required = {'count_cm2', 'separation_nm'};
    for p = 1:numel(required)
        if ~isfield(dipole, required{p}) || isempty(dipole.(required{p}))
            error('%s: dipoles(%d) needs %s', where, m, required{p})
        end
    end
    if dipole.count_cm2 < 0
        error('%s: dipoles(%d).count_cm2 must not be negative (the sign of the dipole is that of separation_nm)', where, m)
    end
end
if isfield(interface, 'transport') && ~isempty(interface.transport)
    transport = interface.transport;
    bad = setdiff(fieldnames(transport), fields.transport, 'stable');
    if numel(bad) == 1
        error('%s: transport.%s is not a field of the transport (the fields are %s)', where, bad{1}, strjoin(fields.transport, ', '))
    elseif ~isempty(bad)
        error('%s: transport.%s are not fields of the transport (the fields are %s)', where, strjoin(reshape(bad, 1, []), ', transport.'), strjoin(fields.transport, ', '))
    end
    model = 'thermionic';
    if isfield(transport, 'model') && ~isempty(transport.model)
        model = transport.model;
    end
    models = [fields.transport_models, fields.contact_transport_models(2:end)];
    if ~any(strcmp(models, model))
        error('%s: transport.model must be %s or %s', where, strjoin(models(1:end - 1), ', '), models{end})
    end
    numbers = {'richardson_A_cm2K2', 'richardson_hole_A_cm2K2', 'image_force_eps_r'};
    for m = 1:numel(numbers)
        if isfield(transport, numbers{m}) && ~isempty(transport.(numbers{m}))
            value = double(transport.(numbers{m}));
            if numel(value) ~= 1 || ~isfinite(value) || value <= 0
                error('%s: transport.%s must be one positive number', where, numbers{m})
            end
        end
    end
end
end
