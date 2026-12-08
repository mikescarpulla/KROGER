function factor = D3RP_light_factor(conditions, t, side)
% Relative light intensity at time t (conditions.light_times_s,
% light_factors; 1 without a table).  See D3RP_light_settings.m.
if nargin < 3
    side = 'left';
end
factor = 1;
hasTable = isfield(conditions, 'light_times_s') && ~isfield(conditions, 'generation_function');
if hasTable
    factor = D3RP_table_value(conditions.light_times_s, conditions.light_factors, t, side);
end
end
