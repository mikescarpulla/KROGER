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
    model = 'thermionic';
    if isfield(interface.transport, 'model') && ~isempty(interface.transport.model)
        model = interface.transport.model;
    end
    if ~any(strcmp(fields.transport_models, model))
        error('%s: transport.model must be %s', where, strjoin(fields.transport_models, ' or '))
    end
end
end
