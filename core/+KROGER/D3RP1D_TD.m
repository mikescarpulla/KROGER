function D3RP_sol = D3RP1D_TD(conditions, defects, rxns, start, precips)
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
%  * external circuit: V_device = V_source(t) - R_s*J
%    (conditions.bias_series_resistance_ohm_cm2, default 0); R_s -> Inf gives
%    the floating (open-circuit) wafer of D3RP1D.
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
%   light, carrier surface velocities (D3RP_thermionic_emission_velocity.m),
%   frozen species, site exclusion and the rest as in KROGER.D3RP1D; both
%   faces are always simulated.
% start (optional, may be []): a previous result of D3RP1D or D3RP1D_TD (same
% database, both faces); the run starts from its last profile, mesh and
% terminal voltage, at t = 0.  Without it the initial state is that of
% D3RP1D (initial bulk, quasi-equilibrium band bending, V = 0).
% Returns the D3RP1D result plus V_applied (source voltage at the output
% times) and currents (one entry per time step, D3RP_postprocess.m); each
% profile has J_species, J_displacement, J_total and flux at the faces.
if exist('D3RP_transient', 'file') ~= 2
    addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'D3RP'));
end
if nargin < 4
    start = [];
end
if nargin < 5
    precips = [];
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
setup = D3RP_build_model(conditions, defects, rxns, precips);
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
hasStart = ~isempty(start);
if hasStart
    if ~isequal(start.names, model.names)
        error('KROGER.D3RP1D_TD: the start result has a different species list')
    end
    if start.symmetric
        error('KROGER.D3RP1D_TD: the start result is a symmetric half wafer; it needs both faces')
    end
    setup.E_ref = start.E_ref;
    if ~hasLayers
        EF_left = setup.E_ref;
        EF_right = setup.E_ref;
    end
    P = start.prof(end);
    mesh = D3RP_mesh_from_nodes(P.x_um'*1e-4, conditions);
    Y0 = [P.psi'/kT; log(max(P.C', 1e-200))];
    drives.vR0 = start.vR(end)/kT;
    fprintf('Start: last profile of the previous run (%d nodes), V = %+.4f V\n', mesh.J, start.vR(end));
    bcL = D3RP_surface_bc(model, conditions, defects, 'left', setup.E_ref, EF_left);
    bcR = D3RP_surface_bc(model, conditions, defects, 'right', setup.E_ref, EF_right);
else
    mesh = D3RP_mesh(conditions, false);
    bcL = D3RP_surface_bc(model, conditions, defects, 'left', setup.E_ref, EF_left);
    bcR = D3RP_surface_bc(model, conditions, defects, 'right', setup.E_ref, EF_right);
    [Y0, info0] = D3RP_initial_profile(model, conditions, mesh, setup.cbulk, setup.E_ref, bcL, bcR, setup.layer_bulk);
    if setup.has_precips
        Y0(1 + model.precips_index, :) = repmat(log(setup.z0 + conditions.solver.c_shift), 1, mesh.J);
    end
    fprintf('Mesh: %d nodes; initial band bending solved (%d Newton iterations)\n', mesh.J, info0.qe_iterations);
end
lightNote = '';
if ~isempty(drives.light)
    lightNote = '; light on';
end
fprintf('Bias: V(0) = %+.4f V, series resistance %g ohm cm2, dV_max %g V%s\n', D3RP_bias_voltage(conditions, 0), bias.series_resistance, bias.dV_max, lightNote);
sol = D3RP_transient(model, conditions, defects, mesh, bcL, bcR, Y0, drives);
D3RP_sol = D3RP_postprocess(sol, model, conditions, defects);
D3RP_sol.V_applied = zeros(size(D3RP_sol.t));
for k = 1:numel(D3RP_sol.t)
    D3RP_sol.V_applied(k) = D3RP_bias_voltage(conditions, D3RP_sol.t(k));
end
D3RP_sol = D3RP_finish_result(D3RP_sol, sol, conditions, defects, setup, false, bcL, bcR);
currents = D3RP_sol.currents;
fprintf('Currents: largest |J| %.3e A/cm2, largest continuity error %.1e\n', max(abs(currents.J_total)), max(currents.continuity_error));
end
