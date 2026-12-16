function choice = solver_choice(conditions)
% The solver name (solver_names.m) that fits the conditions, and why.
% Returns a struct: name, engine (the function that runs it: 'EQ',
% 'qfl_steady_state', 'SQ', 'DK', 'D3RP1D' or 'D3RP1D_TD') and reason (one
% sentence).  The fields read are the ones each engine needs, in this
% order: bias, light or generation fields (D3RP1D_TD), SQ_time (SQ),
% DK_time (DK), qfl_T (qfl_steady_state), T_anneal and t_out (D3RP1D), else
% T_equilibrium (EQ).  An anneal whose defect generation
% (conditions.defect_generation) changes in time is '1D.TD' (engine D3RP1D).
% pyKROGER: pykroger.solvers.solver_choice
deviceFields = {'bias_times_s', 'bias_voltages_V', 'bias_function', 'bias_series_resistance_ohm', 'light_photon_flux_cm2_s', 'generation_function'};
isDevice = false;
for k = 1:numel(deviceFields)
    isDevice = isDevice || local_has(conditions, deviceFields{k});
end
if isDevice && isfield(conditions, 'steady_state') && logical(conditions.steady_state)
    choice = local_choice('1D.SS', 'D3RP1D_TD', 'a wafer started from its steady state under the drive at t = 0 (steady_state)');
    return
end
if isDevice
    changes = local_device_changes(conditions);
    if ~isempty(changes)
        choice = local_choice('1D.TD', 'D3RP1D_TD', ['a wafer where ', strjoin(changes, ', ')]);
        return
    end
    choice = local_choice('1D.TR', 'D3RP1D_TD', 'a wafer with constant bias and light');
    return
end
if local_has(conditions, 'SQ_time')
    choice = local_choice('0D.TD', 'SQ', 'a cooling history (SQ_time)');
    return
end
if local_has(conditions, 'DK_time')
    changes = local_dk_changes(conditions);
    if ~isempty(changes)
        choice = local_choice('0D.TD', 'DK', ['0D kinetics where ', strjoin(changes, ', ')]);
        return
    end
    choice = local_choice('0D.TR', 'DK', '0D kinetics at one temperature with constant generation');
    return
end
if local_has(conditions, 'qfl_T')
    choice = local_choice('0D.SS', 'qfl_steady_state', 'fixed quasi-Fermi levels (qfl_T)');
    return
end
if local_has(conditions, 'T_anneal') && local_has(conditions, 't_out')
    changes = local_defect_generation_changes(conditions);
    if ~isempty(changes)
        choice = local_choice('1D.TD', 'D3RP1D', ['an isothermal wafer anneal where ', strjoin(changes, ', ')]);
        return
    end
    choice = local_choice('1D.TR', 'D3RP1D', 'an isothermal wafer anneal (T_anneal, t_out)');
    return
end
choice = local_choice('0D.EQ', 'EQ', 'no time, drive or wafer fields (T_equilibrium)');
end


function choice = local_choice(name, engine, reason)
choice = struct('name', name, 'engine', engine, 'reason', reason);
end


function has = local_has(conditions, field)
% the field is present and not empty
has = isfield(conditions, field) && ~isempty(conditions.(field));
end


function changes = local_changes(conditions, field)
% a numeric table in the field holds more than one value
changes = local_has(conditions, field) && numel(unique(double(conditions.(field)(:)))) > 1;
end


function reasons = local_device_changes(conditions)
% why the bias, light or generation of a D3RP1D_TD run change in time
reasons = {};
fields = {'bias_function', 'generation_function'};
for k = 1:numel(fields)
    if local_has(conditions, fields{k})
        reasons{end+1} = sprintf('%s is given', fields{k});
    end
end
if local_changes(conditions, 'bias_voltages_V')
    reasons{end+1} = 'bias_voltages_V changes';
end
if local_has(conditions, 'light_photon_flux_cm2_s') && local_changes(conditions, 'light_factors')
    reasons{end+1} = 'light_factors changes';
end
reasons = [reasons, local_defect_generation_changes(conditions)];
end


function reasons = local_defect_generation_changes(conditions)
% why the defect generation (conditions.defect_generation,
% D3RP_defect_generation_setup.m) of a wafer run changes in time: an entry
% whose factors table holds more than one value
reasons = {};
if ~local_has(conditions, 'defect_generation')
    return
end
entries = conditions.defect_generation;
if isstruct(entries)
    entries = num2cell(entries);
end
for k = 1:numel(entries)
    entry = entries{k};
    if isempty(entry)
        continue
    end
    if local_has(entry, 'times_s') && local_changes(entry, 'factors')
        if numel(entries) == 1
            reasons{end+1} = 'defect_generation changes';
        else
            reasons{end+1} = sprintf('defect_generation[%d] changes', k - 1);
        end
    end
end
end


function reasons = local_dk_changes(conditions)
% why the temperature, generation or light of a DK run change in time: the
% shared fields (T_anneal, light_times_s and light_factors,
% defect_generation) or the old names; DK_T wins over T_anneal
reasons = {};
if local_has(conditions, 'DK_T')
    if local_changes(conditions, 'DK_T')
        reasons{end+1} = 'DK_T changes';
    end
elseif local_changes(conditions, 'T_anneal')
    reasons{end+1} = 'T_anneal changes';
end
if local_has(conditions, 'light_times_s') && local_changes(conditions, 'light_factors')
    reasons{end+1} = 'light_factors changes';
end
if local_has(conditions, 'DK_light_time')
    reasons{end+1} = 'DK_light_time is given';
end
reasons = [reasons local_defect_generation_changes(conditions)];
if local_has(conditions, 'DK_generation')
    sources = conditions.DK_generation;
    if isstruct(sources)
        sources = num2cell(sources);
    end
    for k = 1:numel(sources)
        source = sources{k};
        if isfield(source, 'time') && ~isempty(source.time)
            name = '';
            if isfield(source, 'name')
                name = source.name;
            end
            reasons{end+1} = strrep(sprintf('generation %s has a time table', name), '  ', ' ');
        end
    end
end
end
