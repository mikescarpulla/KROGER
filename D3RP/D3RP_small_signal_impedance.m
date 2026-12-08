function Z = D3RP_small_signal_impedance(result, frequency_Hz, periods)
% Impedance Z = V/J (ohm cm^2, complex) of a KROGER.D3RP1D_TD sine run
% (conditions.bias_function = 'sine') from the device voltage and the total
% current of every time step (result.currents).
if nargin < 3
    periods = 2;
end
currents = result.currents;
V = D3RP_lockin(currents.t, currents.V_device, frequency_Hz, periods);
J = D3RP_lockin(currents.t, currents.J_total, frequency_Hz, periods);
Z = V/J;
end
