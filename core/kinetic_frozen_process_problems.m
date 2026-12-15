function problems = kinetic_frozen_process_problems(conditions)
% Messages (errors) about conditions.frozen_processes (see
% kinetic_frozen_processes.m); {} when it is absent or right.  pyKROGER:
% kinetics.frozen_processes.frozen_process_problems.
problems = {};
if ~isfield(conditions, 'frozen_processes') || isempty(conditions.frozen_processes)
    return
end
switches = {'defect_transport', 'charge_exchange', 'defect_reactions'};
lists = {'reactions', 'species'};
options = {'reduced_solver'};
known = [switches, lists, options];
settings = conditions.frozen_processes;
if ischar(settings)
    if strcmp(settings, 'auto')
        problems{end+1} = 'conditions.frozen_processes = ''auto'' (freezing by the time-scale advice of the problem checker) is not built yet: name the processes to freeze';
    else
        problems{end+1} = sprintf('conditions.frozen_processes must be a structure of switches, not ''%s''', settings);
    end
    return
end
if ~isstruct(settings)
    problems{end+1} = ['conditions.frozen_processes must be a structure with the fields ' strjoin(known, ', ')];
    return
end
fields = fieldnames(settings);
for k = 1:numel(fields)
    if ~any(strcmp(fields{k}, known))
        problems{end+1} = sprintf('conditions.frozen_processes.%s is not a known field (known: %s)', fields{k}, strjoin(known, ', '));
    end
end
onOff = [switches, options];
for k = 1:numel(onOff)
    if isfield(settings, onOff{k})
        value = settings.(onOff{k});
        isSwitch = (islogical(value) || isnumeric(value)) && isscalar(value) && any(value == [0 1]);
        if ~isSwitch
            problems{end+1} = sprintf('conditions.frozen_processes.%s must be true or false', onOff{k});
        end
    end
end
for k = 1:numel(lists)
    if isfield(settings, lists{k})
        value = settings.(lists{k});
        isNames = ischar(value) || iscellstr(value) || isstring(value) || isempty(value);
        if ~isNames
            problems{end+1} = sprintf('conditions.frozen_processes.%s must be a list of names', lists{k});
        end
    end
end
end
