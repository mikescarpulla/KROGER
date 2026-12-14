function isPresent = D3RP_problem_check_present(source, field)
% True when the struct has the field and it is not empty.
isPresent = isstruct(source) && isfield(source, field) && ~isempty(source.(field));
end
