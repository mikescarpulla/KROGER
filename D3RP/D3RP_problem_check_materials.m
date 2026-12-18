function report = D3RP_problem_check_materials(conditions, materials, report)
% Warnings for layers whose materials differ from the reference material
% in fields that do not follow each layer yet (only the bands and the
% permittivity do; the carriers, lattice and sites are the reference
% material's in every layer).  Adds to report (D3RP_problem_check.m) if
% given.  pyKROGER: pykroger.d3rp.problem_check.check_materials (same
% messages).
if nargin < 3 || isempty(report)
    report = D3RP_problem_check_new_report();
end
if ~D3RP_layers_name_materials(conditions)
    return
end
[names, items] = D3RP_material_table(materials);
reference_name = D3RP_reference_material_name(conditions);
reference = items{strcmp(names, reference_name)};
seen = {};
source = conditions.layers;
for k = 1:numel(source)
    if iscell(source)
        layer = source{k};
    else
        layer = source(k);
    end
    layer_names = D3RP_layer_material_names(layer, k);
    for m = 1:numel(layer_names)
        name = layer_names{m};
        index = find(strcmp(names, name), 1);
        if strcmp(name, reference_name) || any(strcmp(seen, name)) || isempty(index)
            continue
        end
        seen{end+1} = name;
        differ = D3RP_material_differences(reference, items{index});
        if ~isempty(differ)
            report.warnings{end+1} = sprintf('the material %s differs from the reference material %s in %s: only the bands and the permittivity follow each layer''s material yet; these are taken from %s in every layer', name, reference_name, strjoin(differ, ', '), reference_name);
        end
    end
end
end
