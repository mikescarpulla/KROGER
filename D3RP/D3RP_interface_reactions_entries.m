function entries = D3RP_interface_reactions_entries(conditions)
% The entries of conditions.interfaces as a cell array ({} when off;
% D3RP_interface_reactions_build.m).
% Python: pykroger.d3rp.interface_reactions (interface_list).
entries = {};
if ~isfield(conditions, 'interfaces') || isempty(conditions.interfaces)
    return
end
source = conditions.interfaces;
if iscell(source)
    entries = source(:)';
    return
end
entries = cell(1, numel(source));
for k = 1:numel(source)
    entries{k} = source(k);
end
end
