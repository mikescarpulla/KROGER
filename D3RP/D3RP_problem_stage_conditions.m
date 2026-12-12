function stage_conditions = D3RP_problem_stage_conditions(conditions, stage)
% The conditions of one stage of a D3RP problem (D3RP_problem_run.m): the
% problem's conditions plus the stage's time-dependent conditions (bias,
% light, generation), with conditions.t_out = stage.output_times_s (times
% from the start of the stage).
sections = D3RP_problem_sections();
stage_conditions = conditions;
names = fieldnames(stage);
for k = 1:numel(names)
    field = names{k};
    isRunField = any(strcmp(sections.stage, field)) && ~any(strcmp({'name', 'output_times_s', 'add_at_start'}, field));
    if isRunField
        value = stage.(field);
        if isnumeric(value) && isvector(value)
            value = reshape(value, 1, []);
        end
        stage_conditions.(field) = value;
    elseif ~any(strcmp({'name', 'output_times_s', 'add_at_start'}, field))
        error('D3RP_problem_stage_conditions: stage field %s is not a time-dependent condition (D3RP_problem_sections.m)', field)
    end
end
stage_conditions.t_out = reshape(stage.output_times_s, 1, []);
end
