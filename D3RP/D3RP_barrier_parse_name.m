function [side, carrier, ok] = D3RP_barrier_parse_name(name)
% Side ('left' or 'right') and carrier ('electron' or 'hole') of a barrier
% name; ok is false when the name is not one of these.
% pyKROGER: pykroger.d3rp.barrier.parse_barrier_name
side = '';
carrier = '';
parts = strsplit(strtrim(name));
ok = numel(parts) == 2 && any(strcmp(parts{1}, {'left', 'right'})) && any(strcmp(parts{2}, {'electron', 'hole'}));
if ok
    side = parts{1};
    carrier = parts{2};
end
end
