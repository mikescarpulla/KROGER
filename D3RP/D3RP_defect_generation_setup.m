function setup = D3RP_defect_generation_setup(model, conditions)
% Generation of defects during a stage of KROGER.D3RP1D_TD (off by default):
% a source term in the balances of chosen species, for example the Frenkel
% pairs an ion beam makes while it is on.  Returns [] without
% conditions.defect_generation, else a struct with sources (cell of
% structs: name, species, rate, x_table, values, times, factors),
% breakpoints, jump_times and dfactor_max.
% Inputs (conditions.defect_generation: one struct, a struct array or a cell
% of structs):
%   species         names of the species made (each at the rate below), e.g.
%                   {'Ga_{i}^{+3}', 'V_{Ga}^{-3}'} for Ga Frenkel pairs
%   rate_cm3_s      the rate at the peak of the depth profile (cm^-3 s^-1):
%                   one number, or one per species
%   x_from_um, x_to_um  a uniform rate between these positions (um from the
%                   left face; default the whole wafer), or instead
%   profile_x_um, profile_values  a depth profile, piecewise linear between
%                   the table points, relative to rate_cm3_s and zero outside
%   times_s, factors  the relative rate in time, piecewise linear and held at
%                   its end values outside the table (a time listed twice is
%                   a step; default 1 at all times; D3RP_table_value.m)
%   name            optional label
% conditions.defect_generation_dfactor_max: the largest change of a factor
% per time step (default 0.05).
% The rate is integrated exactly over each control volume
% (D3RP_profile_cell_integrals.m), so the total made per unit area does not
% depend on the mesh; D3RP_defect_generation_source.m gives the source.
% Not in steady-state stages.  Python: pykroger.d3rp.defect_generation.
setup = [];
entries = local_entries(conditions);
if isempty(entries)
    return
end
names = model.names;
sources = cell(1, numel(entries));
breakpoints = zeros(1, 0);
jumpTimes = zeros(1, 0);
for k = 1:numel(entries)
    entry = entries{k};
    label = sprintf('conditions.defect_generation{%d}', k);
    speciesNames = {};
    if isfield(entry, 'species')
        speciesNames = entry.species;
    end
    if ischar(speciesNames)
        speciesNames = {speciesNames};
    end
    if isempty(speciesNames)
        error('%s.species: name the species made', label)
    end
    species = zeros(1, numel(speciesNames));
    missing = {};
    for s = 1:numel(speciesNames)
        index = find(strcmp(names, speciesNames{s}), 1);
        if isempty(index)
            missing{end+1} = speciesNames{s};
        else
            species(s) = index;
        end
    end
    if ~isempty(missing)
        error('%s.species: not simulated species: %s', label, strjoin(missing, ', '))
    end
    rate = NaN;
    if isfield(entry, 'rate_cm3_s')
        rate = double(entry.rate_cm3_s(:));
    end
    if numel(rate) == 1
        rate = repmat(rate, numel(species), 1);
    end
    if numel(rate) ~= numel(species) || any(~isfinite(rate)) || any(rate < 0)
        error('%s.rate_cm3_s: one rate >= 0 (cm^-3 s^-1), or one per species', label)
    end
    if isfield(entry, 'profile_x_um')
        xTable = double(entry.profile_x_um(:))*1e-4;
        values = NaN;
        if isfield(entry, 'profile_values')
            values = double(entry.profile_values(:));
        end
        bad = numel(xTable) < 2 || numel(values) ~= numel(xTable) || any(diff(xTable) <= 0) || any(~isfinite(values)) || any(values < 0);
        if bad
            error('%s.profile_x_um, profile_values: two or more increasing positions (um) and as many values >= 0', label)
        end
    else
        xFrom = -Inf;
        xTo = Inf;
        if isfield(entry, 'x_from_um')
            xFrom = double(entry.x_from_um)*1e-4;
        end
        if isfield(entry, 'x_to_um')
            xTo = double(entry.x_to_um)*1e-4;
        end
        if ~(xTo > xFrom)
            error('%s.x_from_um, x_to_um: x_to_um must be above x_from_um', label)
        end
        xTable = [xFrom; xTo];
        values = [1; 1];
    end
    times = 0;
    factors = 1;
    if isfield(entry, 'times_s')
        times = double(entry.times_s(:));
        factors = NaN;
        if isfield(entry, 'factors')
            factors = double(entry.factors(:));
        end
        if numel(times) ~= numel(factors) || isempty(times)
            error('%s (times_s, factors): the time and value tables need the same (nonzero) length', label)
        end
        if any(diff(times) < 0)
            error('%s (times_s, factors): the times must not decrease', label)
        end
    end
    name = sprintf('source %d', k);
    if isfield(entry, 'name')
        name = char(entry.name);
    end
    sources{k} = struct('name', name, 'species', species, 'rate', rate, 'x_table', xTable, 'values', values, 'times', times, 'factors', factors);
    timeRow = reshape(times, 1, []);
    breakpoints = [breakpoints, unique(timeRow)];
    repeated = [false, diff(timeRow) == 0];
    jumpTimes = [jumpTimes, timeRow(repeated)];
end
dfactorMax = 0.05;
if isfield(conditions, 'defect_generation_dfactor_max')
    dfactorMax = conditions.defect_generation_dfactor_max;
end
setup = struct();
setup.sources = sources;
setup.Ns = model.Ns;
setup.breakpoints = breakpoints;
setup.jump_times = jumpTimes;
setup.dfactor_max = dfactorMax;
end

function entries = local_entries(conditions)
entries = {};
if ~isfield(conditions, 'defect_generation')
    return
end
value = conditions.defect_generation;
if isempty(value)
    return
end
if iscell(value)
    for k = 1:numel(value)
        if ~isempty(value{k})
            entries{end+1} = value{k};
        end
    end
    return
end
for k = 1:numel(value)
    entries{end+1} = value(k);
end
end
