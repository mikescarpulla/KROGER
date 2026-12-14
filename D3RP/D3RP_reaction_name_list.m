function names = D3RP_reaction_name_list(conditions, field)
% The reaction names of conditions.(field) as a row cell array of char
% ({} when the field is missing or empty; one char vector is one name).
% pyKROGER: pykroger.d3rp.trap_tunneling._names
names = {};
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
if isempty(value)
    return
end
if ischar(value) || isstring(value)
    value = cellstr(value);
end
names = reshape(value, 1, []);
names = names(~cellfun(@isempty, names));
end
