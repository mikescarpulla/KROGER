function differ = D3RP_material_differences(reference, other)
% The material fields (other than the bands and the permittivity,
% D3RP_material_fields.m) in which a material differs from the reference
% material.
fields = D3RP_material_fields();
differ = {};
for k = 1:numel(fields.material)
    field = fields.material{k};
    if any(strcmp(fields.band, field))
        continue
    end
    hasA = isfield(reference, field) && ~isempty(reference.(field));
    hasB = isfield(other, field) && ~isempty(other.(field));
    if ~hasA && ~hasB
        continue
    end
    if hasA ~= hasB
        differ{end+1} = field;
        continue
    end
    a = reference.(field);
    b = other.(field);
    if iscell(a) || ischar(a)
        isSame = isequal(cellstr(a), cellstr(b));
    else
        isSame = isequaln(double(a(:)), double(b(:)));
    end
    if ~isSame
        differ{end+1} = field;
    end
end
end
