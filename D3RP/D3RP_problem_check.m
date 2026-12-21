function report = D3RP_problem_check(conditions, defects, rxns, solver, start, report)
% Pre-run problem checker of KROGER.D3RP1D and KROGER.D3RP1D_TD (and of every
% stage of D3RP_problem_run.m, D3RP_problem_check_stages.m).  Checks the
% conditions of one run before it starts and returns a report with three
% lists (cells of text):
%   errors    definite conflicts: the run stops with one message listing
%             every problem and how to fix it
%   warnings  possible conflicts: printed, then the user is asked whether to
%             go on (run option accept_warnings goes on without asking; a
%             run that cannot ask stops), D3RP_problem_check_decide.m
%   notes     printed only (e.g. inputs the solver ignores)
% With no errors and no warnings the run starts.
%   solver    'D3RP1D' or 'D3RP1D_TD'
%   defects, rxns  the databases ([] to skip the checks that need them)
%   start     (optional) the previous result a D3RP1D_TD run starts from
%   report    (optional) a report to add to
% Optional inputs read only here (material section of a problem):
%   band_gap_fit_T_range_K  [T_min, T_max] of the band-gap fit; a
%                           temperature outside it is a warning
%   breakdown_field_V_cm    breakdown field of the material; an expected
%                           field (D3RP_expected_field_V_cm.m) above it is a
%                           warning
% Velocity saturation (D3RP_velocity_saturation_inputs.m): carrier_vsat_cm_s
% <= 0 or a saturating carrier without carrier_vsat_beta >= 1 is an error; an
% expected field that drives a carrier without saturation velocity faster
% than limits.saturation_drift_warning_cm_s is a warning.
% Series resistance (D3RP_series_resistance_problems.m), D3RP1D_TD only: a
% missing or negative bias_series_resistance_ohm, a device_area_cm2 <= 0 and
% the old bias_series_resistance_ohm_cm2 are errors; a missing
% device_area_cm2 is a note (1 cm2 is used, D3RP_device_area.m).
% Thermionic contact (D3RP_thermionic_contact_problems.m), with
% schottky_thermionic_emission_contact: a hand-given band-carrier velocity at
% a Schottky contact, a localized carrier without an explicit one, a missing
% schottky_ifl_eps_r or thermal mass are errors; a Richardson constant more
% than 10 % from 120.17*m* of the electrons, or the switch with no Schottky
% contact, is a warning.  Without the switch, hand-given band velocities at a
% Schottky contact are a note.
% Current step control (conditions.solver.current_step_control): a value
% other than true or false, or a current_atol_A_cm2 that is not one positive
% number, is an error.  Held tunneling floor
% (conditions.solver.tunneling_floor_hold): a value other than true or false
% is an error; the switch on without schottky_tunneling_feedback is a note
% (it does nothing).  Smooth tunneling exit (schottky_tunneling_exit_spread,
% D3RP_schottky_tunneling_exit_shares.m): anything but one number of 0 or
% more is an error; a positive value without schottky_tunneling_feedback is a
% note (it does nothing).
% Tunneling feedback (schottky_tunneling_feedback,
% D3RP_schottky_tunneling_source.m): a value other than true or false, or the
% switch on without schottky_tunneling_mass, schottky_ifl_eps_r and
% schottky_richardson_A_cm2K2 (each one positive number), without a Schottky
% barrier at the left contact (EFs_ref Ec) or on the symmetric half wafer, is
% an error; on with no series resistance (bias_series_resistance_ohm = 0) is
% a warning; on without the thermionic contact is a note.
% Interface defects (conditions.interface_defects,
% D3RP_problem_check_interface_defects.m): bad entries are errors, an unknown
% entry field is a warning.
% Interfaces at the faces (conditions.interfaces,
% D3RP_problem_check_interfaces.m): bad entries and reactions whose charge,
% elements or interface sites do not balance are errors; an irreversible
% reaction or an unknown field is a warning.
% Trap-assisted tunneling and field enhancement
% (schottky_trap_tunneling_*, trap_field_enhancement_*,
% D3RP_problem_check_trap_tunneling.m): bad reaction names or forms, missing
% masses, no Schottky barrier at the left contact and bad depth or coupling
% are errors; a first contact cell coarser than a quarter of the depth is a
% warning.
% Defect generation (conditions.defect_generation,
% D3RP_problem_check_defect_generation.m): a steady-state stage, unknown
% species, bad rates, profiles or time tables are errors; an entry that makes
% net charge is a warning.
% pyKROGER: pykroger.d3rp.problem_check.check_conditions (same messages).
if nargin < 5
    start = [];
end
if nargin < 6 || isempty(report)
    report = D3RP_problem_check_new_report();
end
limits = D3RP_problem_check_limits();
report = local_check_required(conditions, solver, report);
report = D3RP_problem_check_lengths(conditions, defects, report);
report = local_check_signs(conditions, rxns, report);
report = local_check_order(conditions, report);
report = local_check_names(conditions, defects, report);
report = local_check_contacts(conditions, report);
[contactErrors, contactWarnings, contactNotes] = D3RP_thermionic_contact_problems(conditions);
report.errors = [report.errors, contactErrors];
report.warnings = [report.warnings, contactWarnings];
report.notes = [report.notes, contactNotes];
[imageErrors, imageWarnings, imageNotes] = D3RP_image_potential_problems(conditions);
report.errors = [report.errors, imageErrors];
report.warnings = [report.warnings, imageWarnings];
report.notes = [report.notes, imageNotes];
report = local_check_current_step_control(conditions, report);
report = local_check_tunneling_feedback(conditions, solver, report);
report = local_check_tunneling_exit_spread(conditions, report);
barrierProblems = D3RP_barrier_problems(conditions);
for k = 1:numel(barrierProblems)
    if ~any(strcmp(report.errors, barrierProblems{k}))
        report.errors{end+1} = barrierProblems{k};
    end
end
report = local_check_velocity_saturation(conditions, limits, report);
report = D3RP_problem_check_interface_defects(conditions, solver, report);
report = D3RP_problem_check_interfaces(conditions, defects, solver, report);
report = D3RP_problem_check_trap_tunneling(conditions, rxns, solver, report);
report = D3RP_problem_check_defect_generation(conditions, defects, report);
report = D3RP_problem_check_frozen_processes(conditions, defects, rxns, report);
report = local_check_reaction_modes(rxns, report);
report = local_check_warnings(conditions, start, limits, report);
end


function report = local_check_required(conditions, solver, report)
if ~D3RP_problem_check_present(conditions, 'T_anneal')
    report.errors{end+1} = 'the temperature conditions.T_anneal (K) is missing: set it in the material section';
elseif numel(conditions.T_anneal) ~= 1
    report.errors{end+1} = 'conditions.T_anneal of a run is one temperature (K); a temperature history goes in a stage of a problem, as T_anneal with T_anneal_times_s (D3RP_temperature_ramp_pieces.m)';
end
selfHeatingFields = D3RP_self_heating_fields();
for k = 1:numel(selfHeatingFields)
    if D3RP_problem_check_present(conditions, selfHeatingFields{k})
        report.errors{end+1} = sprintf('%s: self-heating runs in a stage of a problem (D3RP_problem_run.m, D3RP_self_heating_setup.m), where the wafer temperature is updated between pieces of the run; a single run is at one temperature', selfHeatingFields{k});
        break
    end
end
hasLayers = ~isempty(D3RP_problem_check_layers(conditions));
if ~hasLayers && ~D3RP_problem_check_present(conditions, 'thickness_um')
    report.errors{end+1} = 'the wafer thickness is missing: set conditions.thickness_um (um) or give conditions.layers';
end
meshFields = {'mesh_h0_nm', 'mesh_ratio', 'mesh_hmax_um'};
meshUnits = {' (nm)', '', ' (um)'};
for k = 1:numel(meshFields)
    if ~D3RP_problem_check_present(conditions, meshFields{k})
        report.errors{end+1} = sprintf('the mesh control conditions.%s is missing: set it in the mesh section%s', meshFields{k}, meshUnits{k});
    end
end
if ~D3RP_problem_check_present(conditions, 't_out')
    report.errors{end+1} = 'the output times conditions.t_out (s) are missing (output_times_s of a problem stage)';
end
isTimeDependent = strcmp(solver, 'D3RP1D_TD');
if isTimeDependent
    hasTable = D3RP_problem_check_present(conditions, 'bias_times_s') && D3RP_problem_check_present(conditions, 'bias_voltages_V');
    if ~hasTable && ~isfield(conditions, 'bias_function')
        report.errors{end+1} = 'the bias is missing: give bias_times_s and bias_voltages_V (or bias_function) in the stage';
    end
    report.errors = [report.errors, D3RP_series_resistance_problems(conditions)];
    [~, areaGiven, areaMessage] = D3RP_device_area(conditions);
    if ~areaGiven
        report.notes{end+1} = areaMessage;
    end
end
sides = {'left', 'right'};
for s = 1:2
    side = sides{s};
    isSchottky = strcmp(D3RP_problem_check_reference(conditions, side), 'Ec');
    if isSchottky && ~D3RP_problem_check_present(conditions, ['EFs_', side, '_eV'])
        report.errors{end+1} = sprintf('the %s contact is a Schottky contact (EFs_ref Ec) but its barrier height conditions.EFs_%s_eV (eV, E_c - E_F at the contact) is missing', side, side);
    end
end
end


function report = local_check_signs(conditions, rxns, report)
% field, meaning, must be positive (true) or zero or positive (false)
checks = {'thickness_um', 'the wafer thickness', true; ...
    'mesh_h0_nm', 'the first mesh spacing', true; ...
    'mesh_hmax_um', 'the largest mesh spacing', true; ...
    'carrier_mu300', 'a carrier mobility', false; ...
    'carrier_hop_D0', 'a hopping prefactor', false; ...
    'num_sites', 'a site density', false; ...
    'fixed_element_concs', 'an element total', false; ...
    'surface_velocity_cm_s', 'the surface exchange velocity', false; ...
    'carrier_surface_velocity_left_cm_s', 'a left contact velocity', false; ...
    'carrier_surface_velocity_right_cm_s', 'a right contact velocity', false; ...
    't_out', 'an output time', false; ...
    'bias_times_s', 'a bias time', false; ...
    'light_times_s', 'a light time', false; ...
    'light_photon_flux_cm2_s', 'the photon flux', false; ...
    'bias_dV_max', 'the largest voltage step', true; ...
    'bias_dt_max_s', 'the largest time step', true; ...
    'T_anneal', 'the temperature', true};
for k = 1:size(checks, 1)
    field = checks{k, 1};
    values = D3RP_problem_check_values(conditions, field);
    values = values(~isnan(values));
    mustBePositive = checks{k, 3};
    if mustBePositive
        isBad = any(values <= 0);
        limit = 'positive';
    else
        isBad = any(values < 0);
        limit = 'zero or positive';
    end
    if isBad
        report.errors{end+1} = sprintf('conditions.%s (%s) must be %s', field, checks{k, 2}, limit);
    end
end
ratio = D3RP_problem_check_values(conditions, 'mesh_ratio');
if any(ratio < 1)
    report.errors{end+1} = 'conditions.mesh_ratio is below 1: the mesh grows away from the faces, so give a ratio >= 1 (e.g. 1.1)';
end
layers = D3RP_problem_check_layers(conditions);
layerFields = {'donor_density_cm3', 'acceptor_density_cm3', 'fixed_element_concs'};
for k = 1:numel(layers)
    layer = layers{k};
    thickness = D3RP_problem_check_values(layer, 'thickness_um');
    if isempty(thickness) || thickness(1) <= 0
        report.errors{end+1} = sprintf('conditions.layers(%d).thickness_um must be positive', k);
    end
    for f = 1:numel(layerFields)
        if any(D3RP_problem_check_values(layer, layerFields{f}) < 0)
            report.errors{end+1} = sprintf('conditions.layers(%d).%s must be zero or positive', k, layerFields{f});
        end
    end
end
hasRxns = isstruct(rxns);
if ~hasRxns
    return
end
rxnFields = {'sigma', 'capture_radius', 'k0'};
rxnMeanings = {'capture cross section', 'capture radius', 'rate prefactor'};
for f = 1:numel(rxnFields)
    values = D3RP_problem_check_values(rxns, rxnFields{f});
    bad = find(values < 0);
    if ~isempty(bad)
        names = rxns.rxn_names(bad(1:min(5, numel(bad))));
        report.errors{end+1} = sprintf('the rxns database has a negative %s (%s) in reaction(s) %s: give a positive value or NaN when unused', rxnMeanings{f}, rxnFields{f}, strjoin(reshape(names, 1, []), ', '));
    end
end
end


function report = local_check_order(conditions, report)
times = D3RP_problem_check_values(conditions, 't_out');
if numel(times) > 1 && any(diff(times) <= 0)
    report.errors{end+1} = 'the output times t_out (output_times_s of a stage) must increase';
end
tableFields = {'bias_times_s', 'light_times_s'};
for k = 1:numel(tableFields)
    times = D3RP_problem_check_values(conditions, tableFields{k});
    if numel(times) > 1 && any(diff(times) < 0)
        report.errors{end+1} = sprintf('conditions.%s must not decrease (a time listed twice is a step)', tableFields{k});
    end
end
hasBiasTable = isfield(conditions, 'bias_times_s') && isfield(conditions, 'bias_voltages_V');
if hasBiasTable && numel(conditions.bias_times_s) ~= numel(conditions.bias_voltages_V)
    report.errors{end+1} = 'bias_times_s and bias_voltages_V need the same length (one voltage per time)';
end
hasLightTable = isfield(conditions, 'light_times_s') && isfield(conditions, 'light_factors');
if hasLightTable && numel(conditions.light_times_s) ~= numel(conditions.light_factors)
    report.errors{end+1} = 'light_times_s and light_factors need the same length (one factor per time)';
end
firstSpacing = D3RP_problem_check_values(conditions, 'mesh_h0_nm');
largestSpacing = D3RP_problem_check_values(conditions, 'mesh_hmax_um');
isOneEach = numel(firstSpacing) == 1 && numel(largestSpacing) == 1;
if isOneEach && firstSpacing > 1e3*largestSpacing
    report.errors{end+1} = sprintf('the first mesh spacing mesh_h0_nm (%g nm) is larger than the largest spacing mesh_hmax_um (%g um = %g nm): make mesh_h0_nm <= 1000*mesh_hmax_um', firstSpacing, largestSpacing, 1e3*largestSpacing);
end
end


function report = local_check_names(conditions, defects, report)
if ~isstruct(defects)
    return
end
carriers = D3RP_problem_check_carrier_names(conditions);
species = [reshape(defects.cs_names, 1, []), carriers];
frozen = local_text_list(conditions, 'frozen_species_names');
for k = 1:numel(frozen)
    if ~any(strcmp(species, frozen{k}))
        report.errors{end+1} = sprintf('frozen_species_names: %s is not a species of the defect database or a carrier', frozen{k});
    end
end
defectNames = [reshape(defects.defect_names, 1, []), reshape(defects.cs_names, 1, [])];
kinetic = local_text_list(conditions, 'kinetic_defect_list');
for k = 1:numel(kinetic)
    if ~any(strcmp(defectNames, kinetic{k}))
        report.errors{end+1} = sprintf('kinetic_defect_list: %s is not a defect of the defect database', kinetic{k});
    end
end
fixed = local_text_list(conditions, 'fixed_element_names');
for k = 1:numel(fixed)
    if ~any(strcmp(defects.element_names, fixed{k}))
        report.errors{end+1} = sprintf('fixed_element_names: %s is not an element of the defect database (%s)', fixed{k}, strjoin(reshape(defects.element_names, 1, []), ', '));
    end
end
end


function names = local_text_list(conditions, field)
names = {};
if ~isfield(conditions, field)
    return
end
names = conditions.(field);
if ischar(names)
    names = {names};
end
if ~iscell(names)
    names = {};
end
end


function report = local_check_contacts(conditions, report)
materialGap = NaN;
if D3RP_problem_check_present(conditions, 'T_anneal')
    try
        bands = kinetic_band_params(conditions.T_anneal(1), conditions);
        materialGap = bands.Eg;
    catch
        materialGap = NaN;
    end
end
sides = {'left', 'right'};
for s = 1:2
    side = sides{s};
    bandGap = local_contact_band_gap(conditions, side, materialGap);
    if ~strcmp(D3RP_problem_check_reference(conditions, side), 'Ec')
        continue
    end
    barrier = D3RP_problem_check_values(conditions, ['EFs_', side, '_eV']);
    if numel(barrier) ~= 1
        continue
    end
    isOutside = barrier < 0 || (isfinite(bandGap) && barrier > bandGap);
    if isOutside
        report.errors{end+1} = sprintf('the Schottky barrier of the %s contact, EFs_%s_eV = %g eV, is outside 0 .. E_g (%.3f eV at T_anneal): give E_c - E_F at the contact', side, side, barrier, bandGap);
    end
end
end


function bandGap = local_contact_band_gap(conditions, side, materialGap)
% Band gap at the contact of side: the material gap, or with layer bands
% (conditions.layers band_gap_eV) the gap of the layer at that face, shifted
% by the temperature dependence of the material gap.
bandGap = materialGap;
if ~isfinite(materialGap)
    return
end
try
    inputs = D3RP_layer_band_inputs(conditions);
catch
    % the layers are wrong: the run reports why
    bandGap = NaN;
    return
end
if isempty(inputs)
    return
end
if strcmp(side, 'left')
    faceGap = inputs.band_gap_eV(1, 1);
else
    faceGap = inputs.band_gap_eV(end, 2);
end
bandGap = materialGap + faceGap - inputs.material.band_gap_eV;
end


function report = local_check_current_step_control(conditions, report)
if ~isfield(conditions, 'solver')
    return
end
solver = conditions.solver;
switchFields = {'current_step_control', 'tunneling_floor_hold'};
for k = 1:numel(switchFields)
    field = switchFields{k};
    if isfield(solver, field)
        value = solver.(field);
        isSwitch = numel(value) == 1 && (islogical(value) || (isnumeric(value) && (value == 0 || value == 1)));
        if ~isSwitch
            report.errors{end+1} = sprintf('conditions.solver.%s must be true or false', field);
        elseif strcmp(field, 'tunneling_floor_hold') && logical(value)
            hasFeedback = isfield(conditions, 'schottky_tunneling_feedback') && logical(conditions.schottky_tunneling_feedback);
            if ~hasFeedback
                report.notes{end+1} = 'conditions.solver.tunneling_floor_hold is on without schottky_tunneling_feedback: it does nothing';
            end
        end
    end
end
if isfield(solver, 'current_atol_A_cm2')
    value = solver.current_atol_A_cm2;
    isPositive = isnumeric(value) && numel(value) == 1 && isfinite(value) && value > 0;
    if ~isPositive
        report.errors{end+1} = 'conditions.solver.current_atol_A_cm2 (the current below which the terminal current does not control the time step) must be one positive number (A/cm2)';
    end
end
end


function report = local_check_tunneling_exit_spread(conditions, report)
% conditions.schottky_tunneling_exit_spread (D3RP_schottky_tunneling_exit_shares.m):
% tau of the smooth tunneling exit, 0 or absent for the deepest exit alone
field = 'schottky_tunneling_exit_spread';
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
isNumber = isnumeric(value) && ~islogical(value) && numel(value) == 1 && isfinite(value) && value >= 0;
if ~isNumber
    report.errors{end+1} = sprintf('conditions.%s (the smooth tunneling exit, in units of the WKB exponent) must be one number, 0 or more (0 for the deepest exit alone)', field);
    return
end
hasFeedback = isfield(conditions, 'schottky_tunneling_feedback') && logical(conditions.schottky_tunneling_feedback);
if value > 0 && ~hasFeedback
    report.notes{end+1} = sprintf('conditions.%s is set without schottky_tunneling_feedback: it does nothing', field);
end
end


function report = local_check_tunneling_feedback(conditions, solver, report)
% conditions.schottky_tunneling_feedback (D3RP_schottky_tunneling_source.m):
% the tunneled electrons fed into the solver at their exit points
field = 'schottky_tunneling_feedback';
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
isSwitch = numel(value) == 1 && (islogical(value) || (isnumeric(value) && (value == 0 || value == 1)));
if ~isSwitch
    report.errors{end+1} = sprintf('conditions.%s must be true or false', field);
    return
end
if ~logical(value)
    return
end
if isfield(conditions, 'schottky_barriers')
    report = D3RP_problem_check_named_barriers(conditions, field, true, report);
else
    needed = {'schottky_tunneling_mass', 'schottky_ifl_eps_r', 'schottky_richardson_A_cm2K2'};
    meanings = {'the tunneling effective mass / m0', 'the relative permittivity of the image-force lowering', 'the Richardson constant of the electrons, A/cm2/K2'};
    for k = 1:numel(needed)
        number = [];
        if isfield(conditions, needed{k}) && isnumeric(conditions.(needed{k}))
            number = conditions.(needed{k});
        end
        isPositive = numel(number) == 1 && isfinite(number) && number > 0;
        if ~isPositive
            report.errors{end+1} = sprintf('%s needs conditions.%s (%s), one positive number', field, needed{k}, meanings{k});
        end
    end
    if ~strcmp(D3RP_problem_check_reference(conditions, 'left'), 'Ec')
        report.errors{end+1} = sprintf('%s needs a Schottky barrier at the left contact (EFs_ref Ec there): the tunneling is computed through the left contact only (name others in schottky_barriers)', field);
    end
end
isHalfWafer = isfield(conditions, 'symmetry_flag') && strcmp(conditions.symmetry_flag, 'On');
if strcmp(solver, 'D3RP1D') && isHalfWafer
    report.errors{end+1} = sprintf('%s needs the full wafer (symmetry_flag Off or Auto): the tunneling current enters the total current through the contact', field);
end
if strcmp(solver, 'D3RP1D_TD') && isfield(conditions, 'bias_series_resistance_ohm')
    resistance = conditions.bias_series_resistance_ohm;
    if isnumeric(resistance) && ~isempty(resistance) && resistance(1) == 0
        report.warnings{end+1} = sprintf('%s is on with no series resistance (bias_series_resistance_ohm = 0): nothing in the circuit limits the tunneling current, which can reach very large values at a high contact field; give the circuit''s resistance', field);
    end
end
isThermionic = D3RP_thermionic_contact_on(conditions, 'left');
if ~isThermionic
    report.notes{end+1} = sprintf('%s adds only the tunneling below the barrier top; the current over the barrier comes from the electron velocity at the contact, given by hand here (schottky_thermionic_emission_contact = true derives it from thermionic emission)', field);
end
end


function mobility = local_low_field_mobility(conditions, k, kind)
% Low-field mobility (cm^2/Vs) of carrier k from its inputs (NaN if none).
mobility = NaN;
mu300 = D3RP_problem_check_values(conditions, 'carrier_mu300');
if k <= numel(mu300) && mu300(k) > 0
    mobility = mu300(k);
    return
end
if ~strcmp(kind, 'localized')
    return
end
hopping = D3RP_problem_check_values(conditions, 'carrier_hop_D0');
barrier = D3RP_problem_check_values(conditions, 'carrier_hop_Em');
hasHopping = k <= numel(hopping) && hopping(k) > 0 && D3RP_problem_check_present(conditions, 'T_anneal');
if hasHopping
    temperatures = D3RP_problem_check_values(conditions, 'T_anneal');
    kT = conditions.kB*temperatures(1);
    barrierEV = 0;
    if k <= numel(barrier) && isfinite(barrier(k))
        barrierEV = barrier(k);
    end
    mobility = hopping(k)*exp(-barrierEV/kT)/kT;
end
end


function report = local_check_velocity_saturation(conditions, limits, report)
% carrier_vsat_cm_s and carrier_vsat_beta (D3RP_velocity_saturation_inputs.m):
% errors for bad values, a warning where the expected field drives a carrier
% without a saturation velocity faster than limits.saturation_drift_warning_cm_s.
% A carrier whose carrier_vsat_cm_s is given as NaN has saturation turned off
% on purpose and gets no warning.
carriers = D3RP_problem_check_carrier_names(conditions);
numCarriers = numel(carriers);
kinds = repmat({'band'}, 1, numCarriers);
if isfield(conditions, 'carrier_kind')
    kinds = conditions.carrier_kind;
end
vsat = D3RP_problem_check_values(conditions, 'carrier_vsat_cm_s');
beta = D3RP_problem_check_values(conditions, 'carrier_vsat_beta');
hasVsat = numel(vsat) == numCarriers;
if hasVsat
    finite = isfinite(vsat);
    if any(finite & vsat <= 0)
        report.errors{end+1} = 'conditions.carrier_vsat_cm_s (a saturation velocity) must be positive; give NaN for a carrier without saturation';
    end
    for k = 1:numCarriers
        hasBeta = numel(beta) == numCarriers && beta(k) >= 1;
        if finite(k) && vsat(k) > 0 && ~hasBeta
            report.errors{end+1} = sprintf('%s has a saturation velocity but no Caughey-Thomas exponent >= 1: give carrier_vsat_beta (e.g. 1 or 2) for it', carriers{k});
        end
    end
end
if ~isfield(conditions, 'T_anneal')
    return
end
field = max(D3RP_expected_field_V_cm(conditions, 'left'), D3RP_expected_field_V_cm(conditions, 'right'));
fast = {};
for k = 1:numCarriers
    if hasVsat && (isnan(vsat(k)) || vsat(k) > 0)
        % a saturation velocity, or NaN: saturation deliberately off
        continue
    end
    kind = 'band';
    if k <= numel(kinds)
        kind = kinds{k};
    end
    drift = local_low_field_mobility(conditions, k, kind)*field;
    if drift > limits.saturation_drift_warning_cm_s
        fast{end+1} = sprintf('%s (%.3g cm/s)', carriers{k}, drift);
    end
end
if ~isempty(fast)
    report.warnings{end+1} = sprintf('the expected field (%.3g V/cm, from |V|/thickness and a depletion estimate) drives %s faster than %g cm/s at their low-field mobility, but they have no saturation velocity: give carrier_vsat_cm_s and carrier_vsat_beta, or NaN to turn saturation off on purpose', field, strjoin(fast, ', '), limits.saturation_drift_warning_cm_s);
end
end


function report = local_check_reaction_modes(rxns, report)
if ~isstruct(rxns) || ~isfield(rxns, 'kb_mode')
    return
end
modes = rxns.kb_mode;
if ischar(modes)
    modes = {modes};
end
count = numel(modes);
attempt = D3RP_problem_check_values(rxns, 'kb_k0');
if numel(attempt) ~= count
    attempt = NaN(count, 1);
end
deltaG = D3RP_problem_check_values(rxns, 'delta_G');
if numel(deltaG) ~= count
    deltaG = NaN(count, 1);
end
isOpen = true(count, 1);
if isfield(rxns, 'open_rxns')
    isOpen = logical(rxns.open_rxns(:));
end
names = rxns.rxn_names;
ignored = {};
for r = 1:count
    if ~isOpen(r)
        continue
    end
    mode = modes{r};
    if strcmp(mode, 'Eb_attempt') && ~(isfinite(attempt(r)) && attempt(r) > 0)
        report.errors{end+1} = sprintf('reaction %s has kb_mode Eb_attempt but no positive attempt frequency kb_k0: give kb_k0 (s^-1) or use DetailedBalance', names{r});
    elseif strcmp(mode, 'delta_G') && ~isfinite(deltaG(r))
        report.errors{end+1} = sprintf('reaction %s has kb_mode delta_G but no delta_G: give delta_G (eV) or use DetailedBalance', names{r});
    elseif strcmp(mode, 'DetailedBalance') && isfinite(deltaG(r))
        report.errors{end+1} = sprintf('reaction %s has kb_mode DetailedBalance and a delta_G, which DetailedBalance ignores: remove delta_G or use kb_mode delta_G', names{r});
    elseif strcmp(mode, 'DetailedBalance') && isfinite(attempt(r))
        ignored{end+1} = names{r};
    end
end
if ~isempty(ignored)
    report.notes{end+1} = sprintf('%d DetailedBalance reaction(s) also store an attempt frequency kb_k0, which DetailedBalance ignores (e.g. %s); rxns_generate writes it for complex dissociation', numel(ignored), ignored{1});
end
end


function report = local_check_warnings(conditions, start, limits, report)
temperature = 300;
if D3RP_problem_check_present(conditions, 'T_anneal')
    temperature = conditions.T_anneal(1);
end
kT = conditions.kB*temperature;
% traps that exchange electrons with the metal need nodes within their depth
trapTunnelingMinNodes = 4;
if ~isempty(D3RP_reaction_name_list(conditions, 'schottky_trap_tunneling_reactions'))
    depth = 20;
    if D3RP_problem_check_present(conditions, 'schottky_trap_tunneling_depth_nm')
        depth = double(conditions.schottky_trap_tunneling_depth_nm(1));
    end
    firstCell = local_first_cell_nm(conditions, start);
    if depth > 0 && firstCell > depth/trapTunnelingMinNodes
        report.warnings{end+1} = sprintf('the first cell at the Schottky contact is %.3g nm, so fewer than %d nodes lie within the %g nm where traps exchange electrons with the metal (schottky_trap_tunneling_reactions): make mesh_h0_nm smaller', firstCell, trapTunnelingMinNodes, depth);
    end
end
% contact cells and the barrier, when the Schottky leakage is computed
computesLeakage = isfield(conditions, 'schottky_tunneling_mass') && strcmp(D3RP_problem_check_reference(conditions, 'left'), 'Ec');
if computesLeakage
    firstCell = local_first_cell_nm(conditions, start);
    if firstCell > limits.contact_cell_max_nm
        report.warnings{end+1} = sprintf('the first cell at the Schottky contact is %.3g nm, coarser than %g nm, so the barrier (and its tunneling leakage) is poorly resolved: make mesh_h0_nm smaller', firstCell, limits.contact_cell_max_nm);
    end
    doping = D3RP_problem_check_face_net_doping(conditions, 'left');
    if isfinite(doping) && doping > 0 && isfield(conditions, 'eps_r')
        debyeLength_nm = 1e7*sqrt(conditions.eps_r*conditions.eps0*kT/(conditions.q*doping));
        if firstCell > limits.contact_cell_max_debye_fraction*debyeLength_nm
            report.warnings{end+1} = sprintf('the first cell at the Schottky contact (%.3g nm) is more than a tenth of the Debye length there (%.3g nm): make mesh_h0_nm smaller', firstCell, debyeLength_nm);
        end
    end
end
% fields above the material's breakdown field
if D3RP_problem_check_present(conditions, 'breakdown_field_V_cm')
    breakdown = conditions.breakdown_field_V_cm(1);
    sides = {'left', 'right'};
    for s = 1:2
        field = D3RP_expected_field_V_cm(conditions, sides{s});
        if field > breakdown
            report.warnings{end+1} = sprintf('the expected field near the %s face (%.3g V/cm, from |V|/thickness and a depletion estimate) is above the breakdown field breakdown_field_V_cm (%.3g V/cm)', sides{s}, field, breakdown);
            break
        end
    end
end
% densities near a site density
sites = D3RP_problem_check_values(conditions, 'num_sites');
sites = sites(isfinite(sites) & sites > 0);
if ~isempty(sites)
    limit = limits.site_density_fraction*min(sites);
    layers = D3RP_problem_check_layers(conditions);
    layerFields = {'donor_density_cm3', 'acceptor_density_cm3'};
    for k = 1:numel(layers)
        for f = 1:numel(layerFields)
            value = D3RP_problem_check_values(layers{k}, layerFields{f});
            if ~isempty(value) && value(1) > limit
                report.warnings{end+1} = sprintf('conditions.layers(%d).%s (%.3g cm^-3) is within 10 %% of a site density (%.3g cm^-3)', k, layerFields{f}, value(1), min(sites));
            end
        end
    end
    totals = D3RP_problem_check_values(conditions, 'fixed_element_concs');
    if any(totals > limit)
        report.warnings{end+1} = sprintf('an element total in fixed_element_concs is within 10 %% of a site density (%.3g cm^-3)', min(sites));
    end
end
% carriers that cannot move but exchange with a contact
carriers = D3RP_problem_check_carrier_names(conditions);
numCarriers = numel(carriers);
kinds = repmat({'band'}, 1, numCarriers);
if isfield(conditions, 'carrier_kind')
    kinds = conditions.carrier_kind;
end
mobility = D3RP_problem_check_values(conditions, 'carrier_mu300');
hopping = D3RP_problem_check_values(conditions, 'carrier_hop_D0');
sides = {'left', 'right'};
for s = 1:2
    field = ['carrier_surface_velocity_', sides{s}, '_cm_s'];
    if ~isfield(conditions, field)
        continue
    end
    velocity = D3RP_problem_check_values(conditions, field);
    if numel(velocity) == 1
        velocity = velocity*ones(numCarriers, 1);
    end
    if numel(velocity) ~= numCarriers
        continue
    end
    for k = 1:numCarriers
        isLocalized = k <= numel(kinds) && strcmp(kinds{k}, 'localized');
        moves = 1;
        if isLocalized && k <= numel(hopping)
            moves = hopping(k);
        elseif k <= numel(mobility)
            moves = mobility(k);
        end
        exchanges = isfinite(velocity(k)) && velocity(k) > 0;
        if exchanges && moves == 0
            report.warnings{end+1} = sprintf('%s cannot move (zero mobility) but exchanges with the %s contact at %g cm/s: set its %s contact velocity to 0, or give it a mobility', carriers{k}, sides{s}, velocity(k), sides{s});
        end
    end
end
% temperature outside the band-gap fit
hasRange = D3RP_problem_check_present(conditions, 'band_gap_fit_T_range_K') && D3RP_problem_check_present(conditions, 'T_anneal');
if hasRange
    range = D3RP_problem_check_values(conditions, 'band_gap_fit_T_range_K');
    isOutside = numel(range) == 2 && (temperature < range(1) || temperature > range(2));
    if isOutside
        report.warnings{end+1} = sprintf('T_anneal = %g K is outside the range of the band-gap fit band_gap_fit_T_range_K (%g .. %g K)', temperature, range(1), range(2));
    end
end
end


function firstCell = local_first_cell_nm(conditions, start)
hasStart = ~isempty(start);
if hasStart
    x_um = start.prof(end).x_um(:);
    firstCell = 1e3*(x_um(2) - x_um(1));
    return
end
firstCell = NaN;
spacing = D3RP_problem_check_values(conditions, 'mesh_h0_nm');
if ~isempty(spacing)
    firstCell = spacing(1);
end
end
