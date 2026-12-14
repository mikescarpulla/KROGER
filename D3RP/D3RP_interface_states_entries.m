function entries = D3RP_interface_states_entries(conditions)
% The entries of conditions.interface_defects as a cell array ({} when off;
% D3RP_interface_states_build.m).
% Python: pykroger.d3rp.interface_states (interface_entries).
entries = {};
if ~isfield(conditions, 'interface_defects') || isempty(conditions.interface_defects)
    return
end
source = conditions.interface_defects;
if iscell(source)
    entries = source(:)';
    return
end
entries = cell(1, numel(source));
for k = 1:numel(source)
    entries{k} = source(k);
end
end
