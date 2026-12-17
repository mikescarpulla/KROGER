function [T_end, other, sink] = D3RP_self_heating_advance(heat, piece_length, electrical_power)
% The wafer temperature after piece_length seconds from the present one
% (heat.T at heat.t; D3RP_self_heating_setup.m), exact for a constant
% electrical power (W) and P_other and T_sink linear in time (as their
% tables are between breakpoints), and the means of P_other (W) and T_sink
% (K) over that time.  Python: self_heating.SelfHeating.advance.
a = heat.t;
b = heat.t + piece_length;
other = 0.5*(D3RP_table_value(heat.power_times, heat.power_W, a, 'after') + D3RP_table_value(heat.power_times, heat.power_W, b));
sink = 0.5*(D3RP_table_value(heat.sink_times, heat.sink_T, a, 'after') + D3RP_table_value(heat.sink_times, heat.sink_T, b));
% the drive u = T_sink + R (P_electrical + P_other), linear over the piece
u_start = D3RP_table_value(heat.sink_times, heat.sink_T, a, 'after') + heat.R*(electrical_power + D3RP_table_value(heat.power_times, heat.power_W, a, 'after'));
u_end = D3RP_table_value(heat.sink_times, heat.sink_T, b) + heat.R*(electrical_power + D3RP_table_value(heat.power_times, heat.power_W, b));
tau = heat.R*heat.C;
lag = 0;
if piece_length > 0
    lag = (u_end - u_start)/piece_length*tau;
end
T_end = u_end - lag + (heat.T - u_start + lag)*exp(-piece_length/tau);
end
