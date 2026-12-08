function V = D3RP_sine_bias(t, conditions)
% Built-in bias function 'sine' of KROGER.D3RP1D_TD (impedance, C-V):
% V = bias_sine_offset_V + bias_sine_amplitude_V*sin(2*pi*bias_sine_frequency_Hz*t)
V = conditions.bias_sine_offset_V + conditions.bias_sine_amplitude_V*sin(2*pi*conditions.bias_sine_frequency_Hz*t);
end
