function out = D3RP_interface_conditions(conditions, materials, interfaces)
% The conditions of a run whose layers place interfaces.
%   run_conditions = D3RP_interface_conditions(conditions, materials, interfaces)
% conditions.layer_interfaces: a struct array or cell array of entries
%   interface    the interface name (interface.name, D3RP_interface_load.m)
%   location     'left' (the front contact), 'right' (the back face) or
%                {front layer name, back layer name} (two neighbouring layers)
% The layers must name materials (D3RP_material_conditions.m).  The
% materials of each interface must be those of the layers on either side
% (at a contact, the semiconductor side; D3RP_interface_check_materials.m);
% an interface placed the other way round is used with its dipoles
% reversed.  interfaces: a cell array of interfaces (or one, or a struct
% with one per field, D3RP_interface_table.m), a variable of its own, never
% stored in the conditions; a script may change their values in memory.
% The result is the conditions of D3RP_material_conditions.m with, for each
% placed interface:
%   front contact   its states as conditions.interface_defects at 'left',
%                   and its sheet species, reactions and fixed dipoles as
%                   one conditions.interfaces entry at 'left' (a fixed dipole
%                   is a dipole sheet species with no reactions, all of its
%                   sites filled; D3RP_interface_reactions_build.m)
%   back face       its sheet species and reactions as a
%                   conditions.interfaces entry at 'right' (states and
%                   dipoles there are not built)
%   between layers  its states as conditions.interface_defects at the
%                   boundary; its dipoles step the electron affinity of every
%                   layer on the far side of the interface from the reference
%                   layer by (count_cm2) q (charge_e) (separation_nm) /
%                   (eps0 eps_r) each; with transport 'thermionic' (the
%                   default) the band carriers cross the boundary by
%                   thermionic emission
%                   (conditions.heterojunction_thermionic_boundaries,
%                   D3RP_assemble.m).  Sheet species and reactions between
%                   layers are not built.
% There is no band offset field: the offset between two layers is the
% difference of their electron affinities plus the dipole steps.  The
% entries it adds carry from_interface (the interface name), so a later
% call removes them before it builds the conditions again;
% out.layer_interfaces_resolved is true (D3RP_interface_check_resolved.m).
% Without conditions.layer_interfaces the result is that of
% D3RP_material_conditions.m.
% pyKROGER: pykroger.d3rp.interface_files.interface_conditions.
if ~D3RP_layers_place_interfaces(conditions)
    out = D3RP_material_conditions(conditions, materials);
    return
end
messages = D3RP_interface_check_materials(conditions, interfaces);
if ~isempty(messages)
    error('%s', messages{1})
end
out = D3RP_material_conditions(conditions, materials);
out = D3RP_interface_strip(out);
fields = D3RP_interface_fields();
[names, items] = D3RP_interface_table(interfaces);
source = D3RP_interface_list(out.layers);
count = numel(source);
defects_added = {};
faces_added = {};
thermionic = [];
% electron energy step (front - back) at each boundary (eV), index boundary + 1
steps = zeros(1, count + 1);
placements = D3RP_interface_placements(out);
for p = 1:numel(placements)
    name = placements(p).interface;
    interface = D3RP_interface_check_fields(items{strcmp(names, name)}, 'interfaces');
    b = placements(p).boundary;
    [front, back] = D3RP_interface_side_materials(out, b);
    orientation = D3RP_interface_orientation(interface, front, back, b, count);
    label = sprintf('the interface %s', name);
    states = local_list_field(interface, 'states');
    dipoles = local_list_field(interface, 'dipoles');
    model = 'thermionic';
    hasTransport = isfield(interface, 'transport') && ~isempty(interface.transport);
    if hasTransport && isfield(interface.transport, 'model') && ~isempty(interface.transport.model)
        model = interface.transport.model;
    end
    isContact = b == 0 || b == count;
    if isContact && hasTransport
        error('%s is a contact and gives transport: the transport of a contact stays in the conditions for now (its barrier and leakage options)', label)
    end
    for m = 1:numel(states)
        if isfield(states{m}, 'location') && ~isempty(states{m}.location)
            error('%s: states(%d) gives a location; the placement says where it is', label, m)
        end
    end
    if b == count && (~isempty(states) || ~isempty(dipoles))
        error('%s: interface states and dipoles at the back face are not built', label)
    end
    hasSheet = false;
    for m = 1:3
        hasSheet = hasSheet || (isfield(interface, fields.reaction{m}) && ~isempty(interface.(fields.reaction{m})));
    end
    if ~isContact && hasSheet
        error('%s: sheet species and reactions between two layers are not built (they are built at the contacts)', label)
    end
    if b == 0
        location = 'left';
    elseif b == count
        location = 'right';
    else
        location = b;
    end
    for m = 1:numel(states)
        entry = states{m};
        entry.location = location;
        entry.from_interface = name;
        defects_added{end + 1} = entry;
    end
    if isContact
        sites = local_list_field(interface, 'sites');
        sheet = local_list_field(interface, 'sheet_species');
        for m = 1:numel(dipoles)
            dipole = dipoles{m};
            dipole_name = sprintf('dipole %d', m);
            if isfield(dipole, 'name') && ~isempty(dipole.name)
                dipole_name = char(dipole.name);
            end
            site_name = sprintf('%s %s sites', name, dipole_name);
            sites{end + 1} = struct('name', site_name, 'density_cm2', dipole.count_cm2);
            species = struct();
            species.name = sprintf('%s %s', name, dipole_name);
            species.charge = 0;
            species.site = site_name;
            species.initial_cm2 = dipole.count_cm2;
            species.dipole_separation_nm = orientation*dipole.separation_nm;
            species.dipole_charge_e = local_number(dipole, 'charge_e', 1);
            species.dipole_eps_r = local_number(dipole, 'eps_r', local_layer_eps_r(out, source, 1));
            sheet{end + 1} = species;
        end
        hasReactions = isfield(interface, 'reactions') && ~isempty(interface.reactions);
        if ~isempty(sheet) || ~isempty(sites) || hasReactions
            entry = struct();
            entry.name = name;
            entry.location = location;
            entry.from_interface = name;
            if ~isempty(sites)
                entry.sites = sites;
            end
            if ~isempty(sheet)
                entry.sheet_species = sheet;
            end
            extra = {'reactions', 'reservoir', 'metal_mu_eV'};
            for m = 1:numel(extra)
                if isfield(interface, extra{m}) && ~isempty(interface.(extra{m}))
                    entry.(extra{m}) = interface.(extra{m});
                end
            end
            faces_added{end + 1} = entry;
        end
    else
        % the permittivity across a dipole: by default that of the back side
        if orientation > 0
            back_eps_r = local_layer_eps_r(out, source, b + 1);
        else
            back_eps_r = local_layer_eps_r(out, source, b);
        end
        step = 0;
        for m = 1:numel(dipoles)
            dipole = dipoles{m};
            eps_r = local_number(dipole, 'eps_r', back_eps_r);
            step = step + dipole.count_cm2*local_number(dipole, 'charge_e', 1)*out.q*dipole.separation_nm*1e-7/(out.eps0*eps_r);
        end
        steps(b + 1) = orientation*step;
        if strcmp(model, 'thermionic')
            thermionic(end + 1) = b;
        end
    end
end
if ~isempty(defects_added)
    out.interface_defects = [D3RP_interface_states_entries(out), defects_added];
end
if ~isempty(faces_added)
    out.interfaces = [D3RP_interface_reactions_entries(out), faces_added];
end
if ~isempty(thermionic)
    out.heterojunction_thermionic_boundaries = sort(thermionic);
end
if any(steps ~= 0)
    % electron energy of each layer relative to layer 1 from the dipole steps
    % in front of it, then relative to the reference layer; a layer whose
    % electrons sit higher by s has its electron affinity lower by s
    energy = [0, -cumsum(steps(2:count))];
    reference = local_reference_index(source);
    shifts = energy - energy(reference);
    layers = out.layers;
    for k = 1:count
        if shifts(k) ~= 0
            chi = out.electron_affinity_eV;
            if isfield(layers(k), 'electron_affinity_eV') && ~isempty(layers(k).electron_affinity_eV)
                chi = layers(k).electron_affinity_eV;
            end
            layers(k).electron_affinity_eV = chi - shifts(k);
        end
    end
    out.layers = layers;
end
out.layer_interfaces_resolved = true;
end


function list = local_list_field(item, name)
list = {};
if isfield(item, name)
    list = D3RP_interface_list(item.(name));
end
end


function value = local_number(item, name, default)
value = default;
if isfield(item, name) && ~isempty(item.(name))
    value = double(item.(name));
end
end


function eps_r = local_layer_eps_r(conditions, source, k)
eps_r = double(conditions.eps_r);
if isfield(source{k}, 'eps_r') && ~isempty(source{k}.eps_r)
    eps_r = double(source{k}.eps_r(1));
end
end


function index = local_reference_index(source)
for k = numel(source):-1:1
    isInsulator = isfield(source{k}, 'insulator_flag') && strcmp(source{k}.insulator_flag, 'On');
    if ~isInsulator
        index = k;
        return
    end
end
error('conditions.layers: every layer is an insulator; one needs to be a semiconductor')
end
