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
%   back face       the same at 'right': its states as
%                   conditions.interface_defects at 'right', and its sheet
%                   species, reactions and fixed dipoles as one
%                   conditions.interfaces entry at 'right'
%   between layers  its states as conditions.interface_defects at the
%                   boundary; its dipoles step the electron affinity of every
%                   layer on the far side of the interface from the reference
%                   layer by (count_cm2) q (charge_e) (separation_nm) /
%                   (eps0 eps_r) each; with transport 'thermionic' (the
%                   default) the band carriers cross the boundary by
%                   thermionic emission
%                   (conditions.heterojunction_thermionic_boundaries,
%                   D3RP_assemble.m); its sheet species, reactions and
%                   blocked species as one conditions.interfaces entry at
%                   the boundary (placed the other way round, X@front and
%                   X@back swap; D3RP_interface_reactions_build.m)
%   either contact  its transport: 'thermionic' (default; a Schottky
%                   contact only) turns
%                   conditions.schottky_thermionic_emission_contact on at
%                   that contact (a [left, right] pair) and sets the shared
%                   schottky_richardson_A_cm2K2,
%                   schottky_richardson_hole_A_cm2K2 and schottky_ifl_eps_r
%                   from richardson_A_cm2K2, richardson_hole_A_cm2K2 and
%                   image_force_eps_r; surface_velocity_cm_s goes to
%                   carrier_surface_velocity_<side>_cm_s ('surface_velocity',
%                   and the localized carriers of 'thermionic');
%                   'equilibrium' leaves the contact velocities out
%                   (equilibrium at the contact node).  The conditions must
%                   not give that contact's transport too.  A contact
%                   without transport keeps the transport of the conditions;
%                   the barrier height stays there (EFs_left_eV,
%                   EFs_right_eV).
% There is no band offset field: the offset between two layers is the
% difference of their electron affinities plus the dipole steps.  The
% entries it adds carry from_interface (the interface name), and the contact
% transport fields it adds are listed in
% conditions.contact_transport_fields_added, so a later call removes them
% before it builds the conditions again (D3RP_interface_strip.m);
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
contact_transport = cell(0, 3);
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
    if ~isContact && hasTransport
        contactFields = fields.transport(2:end);
        given = contactFields(isfield(interface.transport, contactFields));
        if ~any(strcmp(fields.transport_models, model)) || ~isempty(given)
            message = sprintf('%s is between two layers: its transport is ''thermionic'' or ''drift_diffusion'' with no other field', label);
            if ~isempty(given)
                message = sprintf('%s (%s are contact fields)', message, strjoin(given, ', '));
            end
            error('%s', message)
        end
    end
    if isContact && hasTransport
        if b == 0
            contact_transport(end + 1, :) = {'left', interface.transport, label};
        else
            contact_transport(end + 1, :) = {'right', interface.transport, label};
        end
    end
    for m = 1:numel(states)
        if isfield(states{m}, 'location') && ~isempty(states{m}.location)
            error('%s: states(%d) gives a location; the placement says where it is', label, m)
        end
    end
    hasSheet = false;
    for m = 1:3
        hasSheet = hasSheet || (isfield(interface, fields.reaction{m}) && ~isempty(interface.(fields.reaction{m})));
    end
    hasSheet = hasSheet || (isfield(interface, 'blocked_species') && ~isempty(interface.blocked_species));
    if isContact && isfield(interface, 'blocked_species') && ~isempty(interface.blocked_species)
        error('%s: blocked_species is for an interface between two layers', label)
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
            % by default the permittivity of the semiconductor at that contact
            contact_layer = 1;
            if b == count
                contact_layer = count;
            end
            species.dipole_eps_r = local_number(dipole, 'eps_r', local_layer_eps_r(out, source, contact_layer));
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
        if hasSheet
            entry = struct();
            entry.name = name;
            entry.location = location;
            entry.from_interface = name;
            for m = 1:numel(fields.reaction)
                if isfield(interface, fields.reaction{m}) && ~isempty(interface.(fields.reaction{m}))
                    entry.(fields.reaction{m}) = interface.(fields.reaction{m});
                end
            end
            if orientation < 0 && isfield(entry, 'reactions')
                entry.reactions = local_swap_sides(entry.reactions);
            end
            faces_added{end + 1} = entry;
        end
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
for m = 1:size(contact_transport, 1)
    out = local_contact_transport(out, contact_transport{m, 1}, contact_transport{m, 2}, contact_transport{m, 3}, fields);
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


function conditions = local_contact_transport(conditions, side, transport, label, fields)
% Writes the transport of an interface file at a contact into the
% conditions and records what it added (D3RP_interface_strip.m undoes it).
% Each value has one place: a side whose transport the conditions already
% give is an error.
model = 'thermionic';
if isfield(transport, 'model') && ~isempty(transport.model)
    model = transport.model;
end
models = fields.contact_transport_models;
if ~any(strcmp(models, model))
    error('%s is a contact: its transport.model must be %s or %s', label, strjoin(models(1:end - 1), ', '), models{end})
end
added = {};
if isfield(conditions, 'contact_transport_fields_added')
    added = conditions.contact_transport_fields_added;
    if ischar(added)
        added = {added};
    end
    added = reshape(added, 1, []);
end
switchField = 'schottky_thermionic_emission_contact';
velocityField = ['carrier_surface_velocity_', side, '_cm_s'];
sidesOn = D3RP_thermionic_contact_sides(conditions);
isSideOn = D3RP_thermionic_contact_on(conditions, side);
if isfield(conditions, velocityField) || isSideOn
    if isfield(conditions, velocityField)
        given = velocityField;
    else
        given = sprintf('%s (on at the %s contact)', switchField, side);
    end
    error('%s gives the transport of the %s contact, which the conditions also give (conditions.%s): give it in one place', label, side, given)
end
velocity = [];
if isfield(transport, 'surface_velocity_cm_s') && ~isempty(transport.surface_velocity_cm_s)
    velocity = double(transport.surface_velocity_cm_s);
end
if strcmp(model, 'thermionic')
    if ~D3RP_is_schottky_contact(conditions, side)
        error('%s: transport ''thermionic'' needs a Schottky contact (EFs_ref ''Ec'' or ''Ev'' at the %s side)', label, side)
    end
else
    for m = 1:size(fields.contact_global, 1)
        own = fields.contact_global{m, 1};
        if isfield(transport, own) && ~isempty(transport.(own))
            error('%s: transport.%s belongs to the ''thermionic'' transport, not to ''%s''', label, own, model)
        end
    end
end
if strcmp(model, 'surface_velocity') && isempty(velocity)
    error('%s: transport ''surface_velocity'' needs surface_velocity_cm_s (one velocity per carrier, or one for all)', label)
end
if strcmp(model, 'equilibrium') && ~isempty(velocity)
    error('%s: transport ''equilibrium'' takes no surface_velocity_cm_s', label)
end
if ~isempty(velocity)
    conditions.(velocityField) = reshape(velocity, 1, []);
    added{end + 1} = velocityField;
end
if strcmp(model, 'thermionic')
    if isfield(conditions, switchField) && ~isfield(conditions, 'contact_transport_switch_before') && ~any(strcmp(added, switchField))
        conditions.contact_transport_switch_before = conditions.(switchField);
    elseif ~isfield(conditions, switchField)
        added{end + 1} = switchField;
    end
    if strcmp(side, 'left')
        conditions.(switchField) = [true, sidesOn(2)];
    else
        conditions.(switchField) = [sidesOn(1), true];
    end
    for m = 1:size(fields.contact_global, 1)
        own = fields.contact_global{m, 1};
        field = fields.contact_global{m, 2};
        if ~isfield(transport, own) || isempty(transport.(own))
            continue
        end
        value = double(transport.(own)(1));
        if isfield(conditions, field)
            existing = double(conditions.(field)(:));
            isSame = numel(existing) == 1 && existing == value;
            if ~isSame
                error('%s: transport.%s = %g differs from conditions.%s = %g (one value for both contacts): give it in one place', label, own, value, field, existing(1))
            end
            continue
        end
        conditions.(field) = value;
        added{end + 1} = field;
    end
end
if ~isempty(added)
    conditions.contact_transport_fields_added = added;
end
end


function reactions = local_swap_sides(reactions)
% The reactions of an interface placed the other way round: X@front and
% X@back swap.
sides = {'reactant_names', 'product_names'};
for r = 1:numel(reactions)
    if iscell(reactions)
        reaction = reactions{r};
    else
        reaction = reactions(r);
    end
    for f = 1:numel(sides)
        if ~isfield(reaction, sides{f}) || isempty(reaction.(sides{f}))
            continue
        end
        names = reaction.(sides{f});
        if ischar(names)
            names = {names};
        end
        for m = 1:numel(names)
            text = names{m};
            at = strfind(text, '@');
            if isempty(at)
                continue
            end
            tag = lower(strtrim(text(at(end) + 1:end)));
            if strcmp(tag, 'front')
                names{m} = [text(1:at(end)), 'back'];
            elseif strcmp(tag, 'back')
                names{m} = [text(1:at(end)), 'front'];
            end
        end
        reaction.(sides{f}) = names;
    end
    if iscell(reactions)
        reactions{r} = reaction;
    else
        reactions(r) = reaction;
    end
end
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
