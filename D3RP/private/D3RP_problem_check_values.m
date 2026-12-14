function values = D3RP_problem_check_values(source, field)
% A numeric field of a struct as a column of doubles; a missing field, text
% or anything else not numeric gives an empty column.
values = zeros(0, 1);
if ~isstruct(source) || ~isfield(source, field)
    return
end
value = source.(field);
isNumber = isnumeric(value) || islogical(value);
if isNumber
    values = double(value(:));
end
end
