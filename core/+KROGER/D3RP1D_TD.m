function D3RP_sol = D3RP1D_TD(conditions, defects, rxns, start, precips, run_options)
% KROGER.D3RP1D_TD (KROGER.D3RP1D-TD) - time-dependent KROGER.D3RP1D with an
% applied bias, light, and the currents of every mobile charged species.
%
% The wafer model is that of KROGER.D3RP1D (carriers and defects on an equal
% footing, Scharfetter-Gummel fluxes, defect reactions with detailed balance,
% Poisson, fully coupled BDF2 with chord Newton).  D3RP1D_TD adds a voltage
% source with series resistance across the wafer, light, and device
% protocols.  Ideas taken from two device solvers (independent
% implementations; no code from either is used):
%  * Driftfusion (Calado, Gelmetti, Barnes et al., github.com/barnesgroupICL/
%    Driftfusion, AGPL-3.0): voltage protocols (J-V sweeps, steps, sine for
%    impedance), contact surface recombination velocities, series
%    resistance, current decomposition with the displacement current,
%    volume exclusion of the ions (here site exclusion,
%    D3RP_site_exclusion_setup.m), Beer-Lambert light.
%  * the ASU solvers (Unified Solver and PVRD-FASP: Vasileska, Ringhofer,
%    Brinkman, Sankin, Shaik et al.): carriers and defects treated alike with
%    formation-energy detailed balance (already the D3RP1D model), separation
%    of the electronic and the defect time scales - device characteristics
%    (J-V, C-V) "measured" on a fixed defect configuration
%    (conditions.frozen_species_names) between long stress periods - light
%    soaking and bias stress, thermionic-emission contacts, and the
%    staircase I-V schedule from a snapshot (D3RP_bias_table_staircase.m).
%    Their engine decouples the reaction, diffusion and Poisson solvers in
%    Gummel loops (operator splitting, a "DAE" Poisson form) for 2D meshes
%    with ~1e6 unknowns; in 1D the fully implicit, fully coupled BDF2 used
%    here is already L-stable for the stiff reactions (it gives the
%    fast-reaction limit without splitting errors), keeps the discrete
%    current continuous and has local error control.
%
% Conventions:
%  * V (volts) is the potential of the left contact (x = 0) relative to the
%    right contact (x = L); it equals vR*kBT of D3RP1D, so the floating
%    D3RP1D reports its open-circuit voltage on the same scale.
%  * current densities (A/cm^2) are along +x (from the left contact through
%    the wafer to the right one): a resistor has J = V/R > 0.
%  * external circuit: V_device = V_source(t) - R_s*A*J, with R_s
%    (conditions.bias_series_resistance_ohm, ohm, required: no default) and
%    the device area A (conditions.device_area_cm2; 1 cm^2 with a warning
%    when not given; D3RP_series_resistance.m, D3RP_device_area.m); R_s ->
%    Inf gives the floating (open-circuit) wafer of D3RP1D.
%    D3RP_sol.currents.I_total_A = A*J_total.
% Inputs (conditions):
%   bias_times_s, bias_voltages_V  piecewise-linear V_source(t)
%                    (D3RP_table_value.m: a time listed twice is a step; held
%                    at the last value after the table;
%                    D3RP_bias_table_cyclic_sweep.m, D3RP_bias_table_steps.m)
%   bias_function    instead of the table, a function handle or name
%                    f(t, conditions) -> V; 'sine' is built in
%                    (bias_sine_offset_V, bias_sine_amplitude_V,
%                    bias_sine_frequency_Hz; D3RP_small_signal_impedance.m,
%                    D3RP_capacitance_voltage.m)
%   bias_breakpoints_s  (with bias_function) times the steps must hit
%   bias_dV_max      largest change of V per time step (default 0.01 V)
%   bias_dt_max_s    largest time step (default 1/50 period for 'sine')
%   bias_series_resistance_ohm  series resistance of the external circuit
%                    (ohm; required, 0 for none)
%   device_area_cm2  device area (cm^2): R_s*area is the solver's ohm cm^2
%                    and area*J the current in A; without it 1 cm^2, with a
%                    warning on the screen and in D3RP_sol.warnings
%   light, carrier surface velocities (D3RP_thermionic_emission_velocity.m),
%   frozen species, site exclusion and the rest as in KROGER.D3RP1D; both
%   faces are always simulated.
%   interface_defects (optional) electronic states on the left contact and
%                    on layer boundaries (D3RP_interface_states_build.m).  A
%                    run without a start begins with them in equilibrium; a
%                    run from a start takes their densities and phi_metal
%                    from start.interface_states, so the entries must be the
%                    same.  D3RP_sol.interface_states holds their densities,
%                    charges and the barrier Ec(0) - E_F,metal (eV) at the
%                    output times (D3RP_interface_states_outputs.m).
% start (optional, may be []): a previous result of D3RP1D or D3RP1D_TD (same
% database, both faces); the run starts from its last profile, mesh and
% terminal voltage, at t = 0, and the reference Fermi level E_ref of the
% ohmic faces of start (run_options.keep_start_reference = false: the bulk
% Fermi level of this run's conditions instead, for a start at another
% temperature, D3RP_temperature_ramp_pieces.m).  Without it the initial
% state is that of D3RP1D (initial bulk, quasi-equilibrium band bending,
% V = 0).
% Returns the D3RP1D result plus V_applied (source voltage at the output
% times) and currents (one entry per time step, D3RP_postprocess.m); each
% profile has J_species, J_displacement, J_total and flux at the faces.
% run_options (optional struct, may be []): how the run treats the pre-run
% problem check (D3RP_problem_check.m), which runs first, as in
% KROGER.D3RP1D: accept_warnings (default false), check_problem (default
% true) and ask (tests); and keep_start_reference (default true, above).
if exist('D3RP_transient', 'file') ~= 2
    addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'D3RP'));
end
if nargin < 4
    start = [];
end
if nargin < 5
    precips = [];
end
if nargin < 6 || isempty(run_options)
    run_options = struct();
end
% layers that name their own databases (D3RP_layer_database_resolve.m)
[defects, rxns, layer_databases] = D3RP_layer_database_resolve(conditions, defects, rxns);
checksProblem = ~isfield(run_options, 'check_problem') || run_options.check_problem;
if checksProblem
    report = D3RP_problem_check(conditions, defects, rxns, 'D3RP1D_TD', start);
    D3RP_problem_check_decide(report, 'D3RP1D_TD', run_options);
end
growthOn = isfield(conditions, 'surface_growth_flag') && strcmp(conditions.surface_growth_flag, 'On');
if growthOn
    error('KROGER.D3RP1D_TD: surface growth is not supported with an applied bias')
end
bias = D3RP_bias_settings(conditions);
drives = struct('bias', bias, 'light', [], 'vR0', 0);
if D3RP_has_light(conditions)
    drives.light = D3RP_light_settings(conditions);
end
setup = D3RP_build_model(conditions, defects, rxns, precips, layer_databases);
model = setup.model;
kT = conditions.kB*conditions.T_anneal;
% bulk Fermi level at each face (an ohmic face is held at it): that of the
% layer at the face of a layered wafer (conditions.layers), E_ref otherwise
hasLayers = ~isempty(setup.layer_bulk);
EF_left = setup.E_ref;
EF_right = setup.E_ref;
if hasLayers
    EF_left = setup.layer_bulk.EF(1);
    EF_right = setup.layer_bulk.EF(end);
end
interface = [];
hasStart = ~isempty(start);
if hasStart
    if ~isequal(start.names, model.names)
        error('KROGER.D3RP1D_TD: the start result has a different species list')
    end
    if start.symmetric
        error('KROGER.D3RP1D_TD: the start result is a symmetric half wafer; it needs both faces')
    end
    keepStartReference = ~isfield(run_options, 'keep_start_reference') || run_options.keep_start_reference;
    if keepStartReference
        setup.E_ref = start.E_ref;
    end
    if ~hasLayers
        EF_left = setup.E_ref;
        EF_right = setup.E_ref;
    end
    P = start.prof(end);
    mesh = D3RP_mesh_from_nodes(P.x_um'*1e-4, conditions);
    Y0 = [P.psi'/kT; log(max(P.C', 1e-200))];
    drives.vR0 = start.vR(end)/kT;
    fprintf('Start: last profile of the previous run (%d nodes), V = %+.4f V\n', mesh.J, start.vR(end));
    % position-dependent bands of a layered wafer on this mesh (D3RP_band_profile.m)
    model = D3RP_attach_band_profile(model, conditions, mesh);
    setup.model = model;
    bcL = D3RP_contact_surface_bc(model, conditions, defects, 'left', setup.E_ref, EF_left);
    bcR = D3RP_contact_surface_bc(model, conditions, defects, 'right', setup.E_ref, EF_right);
else
    mesh = D3RP_mesh(conditions, false);
    % position-dependent bands of a layered wafer on this mesh (D3RP_band_profile.m)
    model = D3RP_attach_band_profile(model, conditions, mesh);
    setup.model = model;
    bcL = D3RP_contact_surface_bc(model, conditions, defects, 'left', setup.E_ref, EF_left);
    bcR = D3RP_contact_surface_bc(model, conditions, defects, 'right', setup.E_ref, EF_right);
    interface = D3RP_interface_states_build(conditions, model, mesh, bcL, bcR, defects.element_names);
    [Y0, info0] = D3RP_initial_profile(model, conditions, mesh, setup.cbulk, setup.E_ref, bcL, bcR, setup.layer_bulk, interface);
    if setup.has_precips
        Y0(1 + model.precips_index, :) = repmat(log(setup.z0 + conditions.solver.c_shift), 1, mesh.J);
    end
    fprintf('Mesh: %d nodes; initial band bending solved (%d Newton iterations)\n', mesh.J, info0.qe_iterations);
end
% interface states (conditions.interface_defects): their densities at the
% start, in equilibrium with E_ref at the initial state, or those of the start
% result; with an interfacial layer, the metal potential that makes the
% starting state satisfy Gauss's law across the layer
if hasStart
    interface = D3RP_interface_states_build(conditions, model, mesh, bcL, bcR, defects.element_names);
end
startHasStates = hasStart && isfield(start, 'interface_states') && ~isempty(start.interface_states);
if ~isempty(interface)
    % a start result without interface states can be continued with
    % conditions.interfaces alone (sheet species from their initial densities)
    hasInterfaceDefects = isfield(conditions, 'interface_defects') && ~isempty(conditions.interface_defects);
    newStates = ~hasStart || (~startHasStates && ~hasInterfaceDefects);
    if ~newStates
        if ~startHasStates || size(start.interface_states.density_cm2, 1) ~= interface.n_unknowns
            error('KROGER.D3RP1D_TD: conditions.interface_defects or conditions.interfaces differ from those of the start result')
        end
        states = start.interface_states.density_cm2(:, end);
        interface.phi_metal = start.interface_states.phi_metal;
    else
        states = D3RP_interface_states_equilibrium(interface, Y0(1, :), setup.E_ref, kT);
        interface = D3RP_interface_states_metal_potential(interface, model, conditions, mesh, Y0(1, :), exp(Y0(2:end, :)), states);
    end
    drives.interface = interface;
    drives.Z0 = log(states + conditions.solver.c_shift);
elseif startHasStates
    error('KROGER.D3RP1D_TD: the start result has interface states and conditions.interface_defects is empty')
end
lightNote = '';
if ~isempty(drives.light)
    lightNote = '; light on';
end
fprintf('Bias: V(0) = %+.4f V, series resistance %g ohm (%g ohm cm2 over %g cm2), dV_max %g V%s\n', D3RP_bias_voltage(conditions, 0), conditions.bias_series_resistance_ohm, bias.series_resistance, bias.device_area, bias.dV_max, lightNote);
runWarnings = cell(1, 0);
if ~bias.device_area_given
    [~, ~, areaMessage] = D3RP_device_area(conditions);
    runWarnings{1} = areaMessage;
end
for k = 1:numel(runWarnings)
    fprintf('Warning: %s\n', runWarnings{k});
end
steadyInfo = [];
if isfield(conditions, 'steady_state') && logical(conditions.steady_state)
    % 1D.SS: start from the steady state at the drive of t = 0 (D3RP_steady_state.m)
    [Y0, drives.vR0, Z0, steadyInfo] = D3RP_steady_state(model, conditions, defects, mesh, bcL, bcR, Y0, drives);
    if ~isempty(interface)
        drives.Z0 = Z0;
    end
end
sol = D3RP_transient_frozen_defects(model, conditions, defects, mesh, bcL, bcR, Y0, drives);
D3RP_sol = D3RP_postprocess(sol, model, conditions, defects);
if ~isempty(steadyInfo)
    D3RP_sol.steady_state = steadyInfo;
end
if ~isempty(interface)
    D3RP_sol.interface_states = D3RP_interface_states_outputs(interface, sol.Yc, sol.Xc, model.Ns + 1, conditions);
    % sheet charge of states inside the wafer (the left contact's is part of sigma_L)
    inside = false(1, numel(interface.entries));
    for k = 1:numel(interface.entries)
        inside(k) = interface.entries(k).node > 1 && interface.entries(k).node < mesh.J;
    end
    if any(inside)
        sheet = sum(D3RP_sol.interface_states.charge_C_cm2(inside, :), 1);
        D3RP_sol.Q_bulk = D3RP_sol.Q_bulk + sheet;
        D3RP_sol.Q_total = D3RP_sol.Q_total + sheet;
    end
end
D3RP_sol.V_applied = zeros(size(D3RP_sol.t));
for k = 1:numel(D3RP_sol.t)
    D3RP_sol.V_applied(k) = D3RP_bias_voltage(conditions, D3RP_sol.t(k));
end
D3RP_sol = D3RP_finish_result(D3RP_sol, sol, conditions, defects, setup, false, bcL, bcR);
D3RP_sol.warnings = runWarnings;
D3RP_sol.currents.I_total_A = bias.device_area*D3RP_sol.currents.J_total;
currents = D3RP_sol.currents;
fprintf('Currents: largest |J| %.3e A/cm2, largest continuity error %.1e\n', max(abs(currents.J_total)), max(currents.continuity_error));
end
