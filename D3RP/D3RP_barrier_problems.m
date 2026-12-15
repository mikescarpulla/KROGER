function errors = D3RP_barrier_problems(conditions)
% Errors in conditions.schottky_barriers, a cell row of messages, for the
% problem checker (the features that use the barriers check the rest).
% pyKROGER: pykroger.d3rp.barrier.barrier_problems
errors = {};
if ~isfield(conditions, 'schottky_barriers')
    return
end
names = D3RP_barrier_names(conditions);
if isempty(names)
    errors{end + 1} = 'conditions.schottky_barriers is empty: leave it out for the left electron barrier';
end
seen = {};
for k = 1:numel(names)
    [~, ~, ok] = D3RP_barrier_parse_name(names{k});
    if ~ok
        errors{end + 1} = sprintf('conditions.schottky_barriers: ''%s'' is not one of left electron, left hole, right electron, right hole', names{k});
        continue
    end
    if any(strcmp(seen, names{k}))
        errors{end + 1} = sprintf('conditions.schottky_barriers names ''%s'' twice', names{k});
    end
    seen{end + 1} = names{k};
end
end
