function problems = D3RP_start_changes_problems(additions, known, thickness)
% Error texts for the fields of stage.add_at_start (D3RP_start_changes.m);
% known: the species names (cell).  pyKROGER
% d3rp.start_changes.additions_problems.
problems = {};
fields = D3RP_start_changes_fields();
given = fieldnames(additions);
unknown = given(~ismember(given, fields));
if ~isempty(unknown)
    problems{end+1} = sprintf('add_at_start has unknown fields %s (fields: %s)', strjoin(reshape(unknown, 1, []), ', '), strjoin(fields, ', '));
end
species = local_names(additions, 'species');
average = local_names(additions, 'average_species');
if isempty(species) && isempty(average)
    problems{end+1} = 'add_at_start changes nothing: give species and concentrations_cm3, or average_species';
end
if ~isempty(species)
    xFrom = local_number(additions, 'x_from_um');
    xTo = local_number(additions, 'x_to_um');
    isInside = isfinite(xFrom) && isfinite(xTo) && xFrom <= xTo;
    if isfinite(thickness)
        isInside = isInside && 0 <= xFrom && xTo <= thickness*(1 + 1e-9);
    end
    if ~isInside
        problems{end+1} = sprintf('add_at_start x_from_um .. x_to_um (%g .. %g um) is not inside the device (0 .. %g um) or is reversed', xFrom, xTo, thickness);
    end
end
hasProfile = isfield(additions, 'profile_x_um') || isfield(additions, 'profile_values');
if hasProfile
    x = [];
    values = [];
    if isfield(additions, 'profile_x_um')
        x = reshape(double(additions.profile_x_um), 1, []);
    end
    if isfield(additions, 'profile_values')
        values = reshape(double(additions.profile_values), 1, []);
    end
    isGood = numel(x) >= 2 && numel(x) == numel(values) && all(isfinite(x)) && all(diff(x) > 0) && all(isfinite(values)) && all(values >= 0);
    if ~isGood
        problems{end+1} = 'add_at_start.profile_x_um and profile_values must be two or more points of equal number, x increasing, values finite and >= 0';
    end
    if isempty(species)
        problems{end+1} = 'add_at_start.profile_x_um needs species and concentrations_cm3 to shape';
    end
end
for s = 1:numel(average)
    if ~any(strcmp(known, average{s}))
        problems{end+1} = sprintf('add_at_start average species %s is not a species of the defect database or a carrier', average{s});
    end
end
if ~isempty(average)
    xFrom = local_number(additions, 'average_x_from_um');
    xTo = local_number(additions, 'average_x_to_um');
    isInside = isfinite(xFrom) && isfinite(xTo) && xFrom < xTo;
    if isfinite(thickness)
        isInside = isInside && 0 <= xFrom && xTo <= thickness*(1 + 1e-9);
    end
    if ~isInside
        problems{end+1} = sprintf('add_at_start average_x_from_um .. average_x_to_um (%g .. %g um) is not inside the device (0 .. %g um) or is empty', xFrom, xTo, thickness);
    end
elseif isfield(additions, 'average_x_from_um') || isfield(additions, 'average_x_to_um')
    problems{end+1} = 'add_at_start.average_x_from_um needs average_species';
end
if isfield(additions, 'solve_poisson')
    if ~(islogical(additions.solve_poisson) && isscalar(additions.solve_poisson))
        problems{end+1} = 'add_at_start.solve_poisson must be true or false';
    end
end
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


function value = local_number(additions, field)
value = NaN;
if isfield(additions, field) && isnumeric(additions.(field)) && isscalar(additions.(field))
    value = double(additions.(field));
end
end
