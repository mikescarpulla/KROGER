function power = D3RP_self_heating_power(result, conditions)
% The mean electrical power delivered to the device over a run (W;
% D3RP_self_heating_setup.m): A times the integral of J_total V_device over
% the steps (trapezoid rule), over the run's length.  Python:
% self_heating.electrical_power_W.
power = 0;
if ~isfield(result, 'currents') || isempty(result.currents)
    return
end
t = double(result.currents.t(:));
p = double(result.currents.J_total(:)).*double(result.currents.V_device(:));
area = D3RP_device_area(conditions);
if numel(t) < 2 || t(end) <= t(1)
    if ~isempty(p)
        power = area*p(end);
    end
    return
end
power = area*trapz(t, p)/(t(end) - t(1));
end
