function heat = D3RP_self_heating_setup(stage, sink_times, sink_T, T_start)
% Self-heating of the wafer during a stage of a D3RP problem (off by
% default): one uniform wafer temperature T_w from the heat balance
%     C dT_w/dt = P_electrical + P_other - (T_w - T_sink)/R_th,
% with the stage fields
%   self_heating_flag                    'On' or 'Off' (default)
%   self_heating_thermal_resistance_K_W  R_th, wafer to heat sink (K/W)
%   self_heating_heat_capacity_J_K       C, the wafer and what heats with it (J/K)
%   self_heating_power_W                 P_other, other heat into the wafer,
%                                        such as an ion beam (W; one value, or
%                                        a table with
%                                        self_heating_power_times_s, piecewise
%                                        linear, a time listed twice is a
%                                        step; default 0)
%   self_heating_power_times_s           the times of that table (s from the
%                                        start of the stage)
%   self_heating_dT_max_K                the largest change of T_w over one
%                                        piece (default 1 K)
% P_electrical is the electrical power delivered to the device, A J V_device
% (A = device_area_cm2, J = J_total, V_device the voltage across the device
% without the series resistor; D3RP_self_heating_power.m), all of it
% counted as heat: in a steady state that is exact.  At a change of the
% bias the energy that charges the device capacitance (at most about
% C_device V^2 per change) is counted as heat too, and on discharge it comes
% back as negative power; with a heat capacity of a real wafer (1e-3 J/K
% and up) that moves T_w by microkelvins.  A device that gives power out,
% such as a lit solar cell, heats less.  Where in the wafer the heat is made
% does not matter for one uniform T_w, so Joule, recombination and contact
% (Peltier) heat are all in A J V.
%
% T_sink is the stage's temperature: the temperature table of the stage
% (T_anneal with T_anneal_times_s, D3RP_temperature_ramp_table.m) or one
% temperature (the stage's or the material's T_anneal), given here as
% sink_times and sink_T.  The wafer starts at the sink temperature, or at
% T_start (the wafer temperature the stage before ended at, when that stage
% had self-heating too; [] when not).
%
% D3RP_problem_run.m runs such a stage as consecutive pieces, each a
% KROGER.D3RP1D_TD run at one temperature, as for a temperature table: every
% quantity that depends on the temperature is evaluated at the piece's
% temperature, and each piece starts from the last profile of the one
% before.  The temperature is updated between pieces, outside the Newton
% iteration: the length of the next piece (D3RP_self_heating_next_length.m)
% is chosen so that T_w changes by about self_heating_dT_max_K over it (at
% most the time to the next breakpoint of the tables, and at most 4 times
% the piece before; the pieces are also cut at the output times and at the
% times of the drive tables), the piece runs at the mean of T_w at its
% start and its predicted end, and after it the heat balance is integrated
% exactly over the piece (D3RP_self_heating_advance.m) with the piece's mean
% electrical power and P_other and T_sink as their tables (linear between
% breakpoints).  A piece whose T_w changed by more than 1.5
% self_heating_dT_max_K is run again at half the length.
%
% Each piece's result holds result.self_heating: struct t_from_s, t_to_s
% (from the start of the stage), T_run_K (the temperature the piece ran at),
% T_start_K, T_end_K (the wafer temperature at its ends),
% electrical_power_W, other_power_W, sink_T_K (means over the piece).
% D3RP_self_heating_history.m gathers them into the wafer temperature
% against time.  The run's conditions are never changed: each piece's own
% copy of the conditions has its temperature, as for a temperature table.
% Returns the state of the heat balance: R, C, dT_max, duration, the
% tables power_times, power_W, sink_times, sink_T, the cuts (s), and T, t,
% electrical_power and last_length as the pieces go.  Python:
% pykroger.d3rp.self_heating.SelfHeating.
if nargin < 4
    T_start = [];
end
heat.R = double(stage.self_heating_thermal_resistance_K_W);
heat.C = double(stage.self_heating_heat_capacity_J_K);
heat.dT_max = 1;
if isfield(stage, 'self_heating_dT_max_K') && ~isempty(stage.self_heating_dT_max_K)
    heat.dT_max = double(stage.self_heating_dT_max_K);
end
% a piece whose temperature changed by more than redo_factor dT_max is run
% again at half the length, at most max_halvings times; the next piece is
% at most growth times longer than the one before
heat.redo_factor = 1.5;
heat.max_halvings = 8;
heat.growth = 4;
heat.duration = max(double(stage.output_times_s(:)));
heat.power_times = 0;
heat.power_W = 0;
if isfield(stage, 'self_heating_power_W') && ~isempty(stage.self_heating_power_W)
    heat.power_W = double(stage.self_heating_power_W(:))';
    if isfield(stage, 'self_heating_power_times_s') && ~isempty(stage.self_heating_power_times_s)
        heat.power_times = double(stage.self_heating_power_times_s(:))';
    end
end
heat.sink_times = double(sink_times(:))';
heat.sink_T = double(sink_T(:))';
times = [heat.power_times, heat.sink_times, local_drive_times(stage)];
inside = times(times > 0 & times < heat.duration*(1 - 1e-12));
heat.cuts = [unique(inside), heat.duration];
if isempty(T_start)
    heat.T = D3RP_table_value(heat.sink_times, heat.sink_T, 0, 'after');
else
    heat.T = double(T_start);
end
heat.t = 0;
heat.electrical_power = 0;
heat.last_length = [];
end


function times = local_drive_times(stage)
% the output times and the times of the drive tables of a stage (s)
times = double(stage.output_times_s(:))';
fields = {'bias_times_s', 'light_times_s', 'bias_breakpoints_s'};
for k = 1:numel(fields)
    if isfield(stage, fields{k}) && ~isempty(stage.(fields{k}))
        times = [times, double(stage.(fields{k})(:))'];
    end
end
if isfield(stage, 'defect_generation') && ~isempty(stage.defect_generation)
    entries = stage.defect_generation;
    if ~iscell(entries)
        entries = num2cell(entries);
    end
    for k = 1:numel(entries)
        entry = entries{k};
        if isfield(entry, 'times_s') && ~isempty(entry.times_s)
            times = [times, double(entry.times_s(:))'];
        end
    end
end
end
