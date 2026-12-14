function thickness = D3RP_problem_check_thickness_um(conditions)
% Wafer thickness (um): the sum of the layer thicknesses, else
% conditions.thickness_um, else NaN.
layers = D3RP_problem_check_layers(conditions);
if ~isempty(layers)
    thickness = 0;
    for k = 1:numel(layers)
        value = D3RP_problem_check_values(layers{k}, 'thickness_um');
        if ~isempty(value)
            thickness = thickness + value(1);
        end
    end
    return
end
thickness = NaN;
value = D3RP_problem_check_values(conditions, 'thickness_um');
if ~isempty(value)
    thickness = value(1);
end
end
