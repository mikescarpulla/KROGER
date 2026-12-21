function tau = D3RP_schottky_tunneling_exit_spread(conditions)
% conditions.schottky_tunneling_exit_spread: tau of the smooth tunneling exit
% (D3RP_schottky_tunneling_exit_shares.m); 0 (the deepest exit alone) when
% it is absent, empty or not positive.
% pyKROGER: pykroger.d3rp.schottky_tunneling.exit_spread
tau = 0;
if isfield(conditions, 'schottky_tunneling_exit_spread') && ~isempty(conditions.schottky_tunneling_exit_spread)
    value = double(conditions.schottky_tunneling_exit_spread(1));
    if value > 0
        tau = value;
    end
end
end
