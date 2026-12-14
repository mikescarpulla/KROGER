function names = D3RP_problem_check_carrier_names(conditions)
% The carrier names: conditions.carrier_names, else the defaults
% (rxns_reserved.m), as a 1 x n cell.
if ~isfield(conditions, 'carrier_names')
    names = reshape(rxns_reserved(conditions), 1, []);
    return
end
names = conditions.carrier_names;
if ischar(names)
    names = {names};
end
names = reshape(names, 1, []);
end
