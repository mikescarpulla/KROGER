function code = rxns_code(name, defects, carrier_names)
% Index code of a species name in the rxns database:
%   chargestate index in defects.cs_names, or -k for electronic carrier k
%   (carrier_names = rxns_reserved(conditions));
%   0 for an empty or unknown name.
reserved = carrier_names;
code = 0;
isEmpty = isempty(name);
if isEmpty
    return
end
k = find(strcmp(reserved, name));
isRes = ~isempty(k);
if isRes
    code = -k(1);
    return
end
k = find(strcmp(defects.cs_names, name));
isCs = ~isempty(k);
if isCs
    code = k(1);
end
end
