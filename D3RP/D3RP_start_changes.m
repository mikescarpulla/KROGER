function start = D3RP_start_changes(start, additions, conditions, defects)
% The start of a problem stage: the last profile of `start` changed by
% `additions` (stage.add_at_start), for a stage with `conditions`.
% pyKROGER d3rp.start_changes.change_start.
%
% stage.add_at_start holds, all optional:
%   species, concentrations_cm3   one concentration (cm^-3) per species,
%                                 added between x_from_um and x_to_um
%   profile_x_um, profile_values  a depth shape for the added concentrations:
%                                 each species gets concentrations_cm3 times
%                                 the shape, linear between the table points
%                                 and 0 outside them, still only between
%                                 x_from_um and x_to_um (off without them)
%   average_species,              species set to their own average over
%   average_x_from_um,            average_x_from_um .. average_x_to_um (the
%   average_x_to_um               trapezoid integral over the nodes there
%                                 divided by the length they span), done
%                                 before the additions (off without them)
%   solve_poisson                 true: the potential is solved again for the
%                                 changed concentrations with the potential of
%                                 both faces kept, so the stage starts with
%                                 Gauss's law met at every interior node
%                                 (D3RP_poisson_kept_faces.m; default false)
% A carrier held at its contact value (infinite surface velocity, not a
% thermionic contact) keeps its value at that face node when added to or
% averaged.  The derived fields of the changed profile other than C, psi, EC
% and EV are not recomputed (a stage starts from C and psi only).
P = start.prof(end);
x = reshape(P.x_um, 1, []);
J = numel(x);
names = start.names;
average = local_names(additions, 'average_species');
for s = 1:numel(average)
    index = find(strcmp(names, average{s}));
    if isempty(index)
        error('D3RP_problem_run: add_at_start average species %s is not simulated', average{s})
    end
    a = additions.average_x_from_um;
    b = additions.average_x_to_um;
    within = (x >= a - 1e-9) & (x <= b + 1e-9);
    if sum(within) < 2
        error('D3RP_problem_run: add_at_start average range %g .. %g um holds fewer than 2 nodes', a, b)
    end
    xWithin = x(within);
    column = reshape(P.C(:, index), 1, []);
    value = trapz(xWithin, column(within))/(xWithin(end) - xWithin(1));
    nodes = within & ~local_held_nodes(average{s}, conditions, J);
    P.C(nodes, index) = value;
    fprintf('Set %s to its average %.4e cm^-3 at %d nodes (x = %g to %g um)\n', average{s}, value, sum(nodes), a, b);
end
species = local_names(additions, 'species');
amounts = [];
if isfield(additions, 'concentrations_cm3')
    amounts = reshape(double(additions.concentrations_cm3), 1, []);
end
if numel(amounts) ~= numel(species)
    error('D3RP_problem_run: add_at_start needs one concentration per species')
end
if ~isempty(species)
    inside = (x >= additions.x_from_um - 1e-9) & (x <= additions.x_to_um + 1e-9);
    shape = D3RP_start_changes_shape(additions, x);
    hasProfile = isfield(additions, 'profile_x_um') || isfield(additions, 'profile_values');
    how = '';
    if hasProfile
        how = ' times the profile';
    end
    for s = 1:numel(species)
        index = find(strcmp(names, species{s}));
        if isempty(index)
            error('D3RP_problem_run: add_at_start species %s is not simulated', species{s})
        end
        nodes = inside & ~local_held_nodes(species{s}, conditions, J);
        P.C(nodes, index) = P.C(nodes, index) + amounts(s)*reshape(shape(nodes), [], 1);
        fprintf('Added %.3e cm^-3%s of %s at %d nodes (x = %g to %g um)\n', amounts(s), how, species{s}, sum(nodes), additions.x_from_um, additions.x_to_um);
    end
end
solvePoisson = isfield(additions, 'solve_poisson') && additions.solve_poisson;
if solvePoisson
    sp = kinetic_species(defects, conditions, conditions.T_anneal, true);
    charges = zeros(1, numel(names));
    for s = 1:numel(names)
        index = find(strcmp(sp.names, names{s}), 1);
        if isempty(index)
            error('D3RP_problem_run: add_at_start.solve_poisson: no charge for %s', names{s})
        end
        charges(s) = sp.q(index);
    end
    psiOld = reshape(P.psi, 1, []);
    psi = D3RP_poisson_kept_faces(x*1e-4, P.C, psiOld, charges, conditions, local_sheet(start, J, conditions.q));
    shift = psi - psiOld;
    P.psi = reshape(psi, size(P.psi));
    if isfield(P, 'EC')
        P.EC = P.EC - reshape(shift, size(P.EC));
    end
    if isfield(P, 'EV')
        P.EV = P.EV - reshape(shift, size(P.EV));
    end
    fprintf('Potential solved again for the changed concentrations (faces kept): moved by up to %.3g V\n', max(abs(shift)));
end
start.prof(end) = P;
end


function names = local_names(additions, field)
names = {};
if isfield(additions, field) && ~isempty(additions.(field))
    names = additions.(field);
end
if ischar(names)
    names = {names};
end
end


function held = local_held_nodes(name, conditions, J)
% nodes where a carrier keeps its contact value (a Dirichlet face; a
% thermionic contact is Robin)
held = false(1, J);
carrier = find(strcmp(conditions.carrier_names, name));
if isempty(carrier)
    return
end
numCarriers = numel(conditions.carrier_names);
velocityLeft = D3RP_surface_carrier_velocity(conditions, 'left', numCarriers);
velocityRight = D3RP_surface_carrier_velocity(conditions, 'right', numCarriers);
thermionicLeft = D3RP_thermionic_contact_carriers(conditions, 'left');
thermionicRight = D3RP_thermionic_contact_carriers(conditions, 'right');
if isinf(velocityLeft(carrier)) && ~thermionicLeft(carrier)
    held(1) = true;
end
if isinf(velocityRight(carrier)) && ~thermionicRight(carrier)
    held(end) = true;
end
end


function sheet = local_sheet(start, J, e)
% sheet charge (e cm^-2) of the interface states at the last output
sheet = zeros(1, J);
if ~isfield(start, 'interface_states') || isempty(start.interface_states)
    return
end
states = start.interface_states;
for entry = 1:numel(states.node)
    node = states.node(entry);
    sheet(node) = sheet(node) + states.charge_C_cm2(entry, end)/e;
end
end
