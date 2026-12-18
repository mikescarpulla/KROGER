function material = D3RP_material_from_conditions(conditions, name, description, sources)
% A material (struct) holding the material fields (D3RP_material_fields.m)
% of a conditions struct, e.g. to write a material file
% (D3RP_material_save.m) from an existing set-up.
% pyKROGER: pykroger.d3rp.material_files.material_from_conditions.
if nargin < 3
    description = '';
end
if nargin < 4
    sources = '';
end
fields = D3RP_material_fields();
material.format = 'KROGER material 1';
material.name = name;
material.description = description;
material.sources = sources;
for k = 1:numel(fields.material)
    field = fields.material{k};
    if isfield(conditions, field) && ~isempty(conditions.(field))
        material.(field) = conditions.(field);
    end
end
end
