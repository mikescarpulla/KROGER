function stage_conditions = D3RP_problem_stage_conditions(conditions, stage)
% The conditions of one stage of a D3RP problem (D3RP_problem_run.m): the
% problem's conditions plus the stage's time-dependent conditions (bias,
% light, generation), with conditions.t_out = stage.output_times_s (times
% from the start of the stage).  The temperature fields
% (D3RP_temperature_ramp_fields.m) and the self-heating fields
% (D3RP_self_heating_fields.m) are run by D3RP_problem_run.m and left out.
sections = D3RP_problem_sections();
stage_conditions = conditions;
notRun = [{'name', 'output_times_s', 'add_at_start'}, D3RP_temperature_ramp_fields(), D3RP_self_heating_fields()];
names = fieldnames(stage);
for k = 1:numel(names)
    field = names{k};
    isRunField = any(strcmp(sections.stage, field)) && ~any(strcmp(notRun, field));
    if isRunField
        value = stage.(field);
        if isnumeric(value) && isvector(value)
            value = reshape(value, 1, []);
        end
        stage_conditions.(field) = value;
    elseif ~any(strcmp(notRun, field))
        error('D3RP_problem_stage_conditions: stage field %s is not a time-dependent condition; %s', field, field_place(sections, field))
    end
end
stage_conditions.t_out = reshape(stage.output_times_s, 1, []);
end

function place = field_place(sections, field)
% Where a field that a stage cannot set belongs, for the error message
% (same words as pyKROGER problem.py).
place = 'it is not a field of a problem file';
section_names = {'material', 'kinetics', 'boundary_conditions', 'initial_conditions', 'mesh'};
for k = 1:numel(section_names)
    if any(strcmp(sections.(section_names{k}), field))
        place = sprintf('it belongs in the %s section', section_names{k});
        return
    end
end
end
