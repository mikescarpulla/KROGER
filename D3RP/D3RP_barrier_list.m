function barriers = D3RP_barrier_list(model, conditions)
% Descriptions (D3RP_barrier_make.m) of every barrier of
% conditions.schottky_barriers (default the left electron barrier), a cell row.
% pyKROGER: pykroger.d3rp.barrier.schottky_barriers
names = D3RP_barrier_names(conditions);
barriers = cell(1, numel(names));
for k = 1:numel(names)
    barriers{k} = D3RP_barrier_make(model, conditions, names{k});
end
end
