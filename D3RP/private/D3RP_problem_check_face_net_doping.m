function doping = D3RP_problem_check_face_net_doping(conditions, side)
% |N_D - N_A| (cm^-3) of the layer at the left or right face; NaN without
% layers.
doping = NaN;
layers = D3RP_problem_check_layers(conditions);
if isempty(layers)
    return
end
layer = layers{1};
if strcmp(side, 'right')
    layer = layers{end};
end
donors = D3RP_problem_check_values(layer, 'donor_density_cm3');
acceptors = D3RP_problem_check_values(layer, 'acceptor_density_cm3');
if isempty(donors)
    donors = 0;
end
if isempty(acceptors)
    acceptors = 0;
end
doping = abs(donors(1) - acceptors(1));
end
