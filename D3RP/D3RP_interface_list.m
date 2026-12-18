function list = D3RP_interface_list(value)
% A struct array, a cell array or one struct as a 1 x n cell array ({} when
% empty).
list = {};
if isempty(value)
    return
end
if iscell(value)
    list = reshape(value, 1, []);
    return
end
list = cell(1, numel(value));
for k = 1:numel(value)
    list{k} = value(k);
end
end
