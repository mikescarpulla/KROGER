function V = D3RP_bias_voltage(conditions, t, side)
% Source voltage V(t) (V, left contact relative to the right one) of
% KROGER.D3RP1D_TD: from conditions.bias_function (a function handle or name,
% called as f(t, conditions); 'sine' = D3RP_sine_bias) or from the table
% conditions.bias_times_s, bias_voltages_V (D3RP_table_value.m; side 'left'
% or 'after' at a step).
if nargin < 3
    side = 'left';
end
hasFunction = isfield(conditions, 'bias_function');
if hasFunction
    fun = conditions.bias_function;
    if ischar(fun)
        if strcmp(fun, 'sine')
            fun = @D3RP_sine_bias;
        else
            fun = str2func(fun);
        end
    end
    V = fun(t, conditions);
    return
end
V = D3RP_table_value(conditions.bias_times_s, conditions.bias_voltages_V, t, side);
end
