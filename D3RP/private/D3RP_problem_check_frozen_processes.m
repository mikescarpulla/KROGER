function report = D3RP_problem_check_frozen_processes(conditions, defects, rxns, report)
% conditions.frozen_processes (kinetic_frozen_processes.m): the fields and
% switches, the names it gives, and a note of what is frozen.  pyKROGER:
% d3rp.problem_check._check_frozen_processes.
if ~isfield(conditions, 'frozen_processes') || isempty(conditions.frozen_processes)
    return
end
problems = kinetic_frozen_process_problems(conditions);
if ~isempty(problems)
    report.errors = [report.errors, problems];
    return
end
settings = kinetic_frozen_processes(conditions);
if isstruct(rxns)
    for k = 1:numel(settings.reactions)
        if ~any(strcmp(rxns.rxn_names, settings.reactions{k}))
            report.errors{end+1} = sprintf('conditions.frozen_processes.reactions: %s is not a reaction of the rxns database', settings.reactions{k});
        end
    end
end
if isstruct(defects)
    species = [reshape(cellstr(defects.cs_names), 1, []), D3RP_problem_check_carrier_names(conditions)];
    for k = 1:numel(settings.species)
        if ~any(strcmp(species, settings.species{k}))
            report.errors{end+1} = sprintf('conditions.frozen_processes.species: %s is not a species of the defect database or a carrier', settings.species{k});
        end
    end
end
summary = kinetic_frozen_process_summary(settings);
if ~isempty(summary)
    report.notes{end+1} = ['Frozen processes (conditions.frozen_processes): ' summary];
end
end
