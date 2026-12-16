function report = D3RP_problem_check_defect_generation(conditions, defects, report)
% Pre-run checks of conditions.defect_generation
% (D3RP_defect_generation_setup.m), called by D3RP_problem_check.m.  Errors:
% a steady-state stage (its element totals are conserved), a
% defect_generation_dfactor_max that is not one positive number, an entry
% with no species or one that is not a species of the defect database or a
% carrier, a rate that is not one number >= 0 or one per species, a bad
% depth profile or position range, a bad time table.  Warning: an entry that
% makes net charge (sum of rate*charge not zero).
% pyKROGER: pykroger.d3rp.problem_check (_check_defect_generation, same
% messages, with 1-based entry numbers here).
entries = local_entries(conditions);
if isempty(entries)
    return
end
if isfield(conditions, 'steady_state') && logical(conditions.steady_state)
    report.errors{end+1} = 'conditions.defect_generation cannot be used in a steady-state stage (steady_state true): the element totals of a steady state are conserved';
end
if isfield(conditions, 'defect_generation_dfactor_max') && ~local_positive_number(conditions, 'defect_generation_dfactor_max')
    report.errors{end+1} = 'conditions.defect_generation_dfactor_max must be one positive number';
end
carriers = D3RP_problem_check_carrier_names(conditions);
carrierQ = [-1, 1, NaN(1, max(numel(carriers) - 2, 0))];
if isfield(conditions, 'carrier_q') && ~isempty(conditions.carrier_q)
    carrierQ = double(conditions.carrier_q(:)');
end
speciesNames = carriers;
speciesQ = NaN(1, numel(carriers));
for k = 1:numel(carriers)
    if k <= numel(carrierQ)
        speciesQ(k) = carrierQ(k);
    end
end
hasDefects = ~isempty(defects);
if hasDefects
    csNames = reshape(cellstr(defects.cs_names), 1, []);
    for k = 1:numel(csNames)
        speciesNames{end+1} = csNames{k};
        speciesQ(end+1) = defects.cs_q(k);
    end
end
for k = 1:numel(entries)
    entry = entries{k};
    label = sprintf('conditions.defect_generation[%d]', k);
    names = {};
    if isfield(entry, 'species')
        names = entry.species;
    end
    if ischar(names)
        names = {names};
    end
    if isempty(names)
        report.errors{end+1} = [label '.species: name the species made'];
        continue
    end
    if hasDefects
        unknown = {};
        for s = 1:numel(names)
            if ~any(strcmp(speciesNames, names{s}))
                unknown{end+1} = names{s};
            end
        end
        if ~isempty(unknown)
            report.errors{end+1} = [label '.species: not a species of the defect database or a carrier: ' strjoin(unknown, ', ')];
            continue
        end
    end
    rate = NaN;
    if isfield(entry, 'rate_cm3_s')
        rate = double(entry.rate_cm3_s(:)');
    end
    if numel(rate) == 1
        rate = repmat(rate, 1, numel(names));
    end
    if numel(rate) ~= numel(names) || any(~isfinite(rate)) || any(rate < 0)
        report.errors{end+1} = [label '.rate_cm3_s: one rate >= 0 (cm^-3 s^-1), or one per species'];
        continue
    end
    if isfield(entry, 'profile_x_um')
        xTable = double(entry.profile_x_um(:));
        values = NaN;
        if isfield(entry, 'profile_values')
            values = double(entry.profile_values(:));
        end
        bad = numel(xTable) < 2 || numel(values) ~= numel(xTable) || any(diff(xTable) <= 0) || any(~isfinite(values)) || any(values < 0);
        if bad
            report.errors{end+1} = [label '.profile_x_um, profile_values: two or more increasing positions (um) and as many values >= 0'];
        end
    else
        xFrom = -Inf;
        xTo = Inf;
        if isfield(entry, 'x_from_um')
            xFrom = double(entry.x_from_um);
        end
        if isfield(entry, 'x_to_um')
            xTo = double(entry.x_to_um);
        end
        if ~(xTo > xFrom)
            report.errors{end+1} = [label '.x_from_um, x_to_um: x_to_um must be above x_from_um'];
        end
    end
    if isfield(entry, 'times_s')
        times = double(entry.times_s(:));
        factors = NaN;
        if isfield(entry, 'factors')
            factors = double(entry.factors(:));
        end
        bad = isempty(times) || numel(factors) ~= numel(times) || any(diff(times) < 0) || any(~isfinite(factors)) || any(factors < 0);
        if bad
            report.errors{end+1} = [label '.times_s, factors: nondecreasing times (s) and as many factors >= 0'];
        end
    end
    net = 0;
    for s = 1:numel(names)
        index = find(strcmp(speciesNames, names{s}), 1);
        if ~isempty(index) && isfinite(speciesQ(index))
            net = net + rate(s)*speciesQ(index);
        end
    end
    scale = max(max(rate), 1e-300);
    if abs(net) > 1e-12*scale
        report.warnings{end+1} = sprintf('%s makes net charge (%.3g e cm^-3 s^-1 at the peak): add the carriers that balance it unless the charge is meant to come from outside', label, net);
    end
end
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

function isPositive = local_positive_number(conditions, field)
isPositive = false;
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
isPositive = isnumeric(value) && numel(value) == 1 && isfinite(value) && value > 0;
end
