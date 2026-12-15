function names = D3RP_barrier_names(conditions)
% The barriers of conditions.schottky_barriers as 'side carrier' text, a cell
% row (default: {'left electron'}).  See D3RP_barrier_make.m.
% pyKROGER: pykroger.d3rp.barrier.barrier_names
if ~isfield(conditions, 'schottky_barriers')
    names = {'left electron'};
    return
end
value = conditions.schottky_barriers;
if ischar(value)
    value = {value};
end
names = {};
for k = 1:numel(value)
    name = lower(strjoin(strsplit(strtrim(char(value{k}))), ' '));
    if ~isempty(name)
        names{end + 1} = name;
    end
end
end
