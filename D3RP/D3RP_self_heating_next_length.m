function piece_length = D3RP_self_heating_next_length(heat)
% The length of the next piece of a stage with self-heating
% (D3RP_self_heating_setup.m): to the next cut, about dT_max of change at
% the present rate, at most heat.growth times the piece before, and no
% sliver left before the cut.  Python: self_heating.SelfHeating.next_length.
ahead = heat.cuts(heat.cuts > heat.t*(1 + 1e-12) + 1e-300);
remaining = min(ahead) - heat.t;
[~, other, sink] = D3RP_self_heating_advance(heat, remaining, heat.electrical_power);
rate = (heat.electrical_power + other - (heat.T - sink)/heat.R)/heat.C;
piece_length = remaining;
if rate ~= 0
    piece_length = min(piece_length, heat.dT_max/abs(rate));
end
if ~isempty(heat.last_length)
    piece_length = min(piece_length, heat.growth*heat.last_length);
end
if remaining - piece_length < 1e-3*remaining
    piece_length = remaining;
end
piece_length = max(piece_length, 1e-12*max(heat.duration, 1e-30));
end
