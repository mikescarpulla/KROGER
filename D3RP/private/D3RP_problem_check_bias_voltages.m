function voltages = D3RP_problem_check_bias_voltages(conditions)
% Source voltages of the bias table (column); with a bias function the
% lowest and highest voltage of its sine; empty with no bias.
if isfield(conditions, 'bias_function')
    offset = 0;
    amplitude = 0;
    if isfield(conditions, 'bias_sine_offset_V')
        offset = conditions.bias_sine_offset_V;
    end
    if isfield(conditions, 'bias_sine_amplitude_V')
        amplitude = abs(conditions.bias_sine_amplitude_V);
    end
    voltages = [offset - amplitude; offset + amplitude];
    return
end
voltages = D3RP_problem_check_values(conditions, 'bias_voltages_V');
end
