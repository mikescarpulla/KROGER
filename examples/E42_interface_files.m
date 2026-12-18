%% E42_interface_files.m
% Interface definition files and where a wafer places them
% (D3RP/D3RP_interface_*.m; off unless conditions.layer_interfaces is set).
% An interface file (format "KROGER interface 1", shared with pyKROGER)
% describes one specific interface: the materials on either side, its
% orientation and termination, fixed dipoles (number per area and length as
% separate inputs), electronic states, sheet species and the transport
% across it (thermionic emission by default).  There is no band offset
% field: the offset is the difference of the electron affinities plus the
% dipole step.  The same two materials with another orientation are another
% interface, with a file of its own.  The AB p/n junction of E40:
%   (a) an interface file round-trips, is not overwritten and has no band
%       offset field
%   (b) fixed dipoles between two layers step the bands exactly as the same
%       change of electron affinity; placed the other way round they reverse
%   (c) thermionic transport and interface states go to the boundary, the
%       same as given directly in the conditions
%   (d) a contact interface: its dipoles become a dipole sheet species
%   (e) the refusals
%   (f) a problem with interface files, then the interface in memory, then
%       one value changed in memory, and the results record
%   (g) interface states follow the bands of their node
%   (h) the transport of a contact from the interface file: thermionic
%       emission, equilibrium or a surface velocity give the same
%       conditions as the same transport given in the conditions; one place
%       for each value; a run pinned against pyKROGER
% pyKROGER: tests/test_d3rp_interface_files.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
NA = 1e17;
ND = 1e16;
CHI = 4.0;
DCHI = 0.1;
% dipoles per cm^2, their length (nm) and the permittivity across them
COUNT = 1e13;
LENGTH = 0.2;
EPS_DIPOLE = 5;
JUNCTION = 'AB/AB-wide (001)';
parameters = D3RP_hypothetical_AB_parameters();
parameters.acceptor_total_cm3 = 1e5;
parameters.donor_total_cm3 = 1e5;
parameters.donor_mobility_cm2_Vs = 0;
parameters.right_donor_concentration_cm3 = 1e5;
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
conditions = rmfield(conditions, 'thickness_um');
conditions.EFs_ref = {'bulk', 'bulk'};
conditions.carrier_vsat_cm_s = [NaN, NaN];
conditions.carrier_vsat_beta = [NaN, NaN];
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.steady_state = true;
conditions.mesh_hmax_um = 0.02;
conditions.bias_times_s = 0;
conditions.bias_voltages_V = 0;
conditions.t_out = [1e-9, 1e-6];
conditions.electron_affinity_eV = CHI;
options.accept_warnings = true;
material = D3RP_material_from_conditions(conditions, 'AB', 'hypothetical AB (placeholder values)');
wide = material;
wide.name = 'AB-wide';
wide.electron_affinity_eV = CHI + DCHI;
wide.EgRef = parameters.band_gap_eV + 0.2;
fields = D3RP_material_fields();
plain = conditions;
plain = rmfield(plain, intersect(fieldnames(plain), fields.material));
plain.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND}, 'material', {'AB', 'AB-wide'});
placed = plain;
placed.layer_interfaces = struct('interface', JUNCTION, 'location', {{'p', 'n'}});
% the interface: made in memory here (D3RP_interface_load.m reads a file)
junction = struct();
junction.name = JUNCTION;
junction.description = 'made-up interface for the examples';
junction.orientation = '(001)';
junction.termination = 'A-terminated';
junction.materials = {'AB', 'AB-wide'};
dipole = struct('name', 'bond dipoles', 'count_cm2', COUNT, 'separation_nm', LENGTH, 'eps_r', EPS_DIPOLE);
state = struct();
state.name = 'junction states';
state.kind = 'acceptor';
state.sheet_density_cm2 = 1e10;
state.center_below_Ec_eV = 0.6;
state.capture_carriers = {'e^{-}', 'h^{+}'};
state.capture_cross_section_cm2 = [1e-15, 1e-15];
step = COUNT*conditions.q*LENGTH*1e-7/(conditions.eps0*EPS_DIPOLE);
fprintf('dipole step %.4f eV\n', step);

fprintf('\n(a) an interface file round-trips, is not overwritten and has no band offset field\n');
complete = junction;
complete.dipoles = dipole;
complete.states = state;
complete.transport = struct('model', 'thermionic');
file = [tempname, '.json'];
D3RP_interface_save(file, complete);
back = D3RP_interface_load(file);
mismatch = double(~strcmp(back.name, JUNCTION)) + double(~isequal(back.materials, {'AB', 'AB-wide'}));
mismatch = mismatch + double(~strcmp(back.orientation, '(001)')) + double(~strcmp(back.termination, 'A-terminated'));
mismatch = mismatch + double(back.dipoles(1).count_cm2 ~= COUNT) + double(back.dipoles(1).separation_nm ~= LENGTH);
mismatch = mismatch + double(~strcmp(back.states(1).kind, 'acceptor')) + double(~strcmp(back.transport.model, 'thermionic'));
report_check('every field comes back the same', mismatch, 0);
isRefused = false;
try
    D3RP_interface_save(file, complete);
catch
    isRefused = true;
end
report_check('an existing file is not overwritten', double(~isRefused), 0);
D3RP_interface_save(file, complete, true);
delete(file);
refused = 0;
bad = junction;
bad.band_offset_eV = 0.3;
try
    D3RP_interface_save([tempname, '.json'], bad);
catch failure
    refused = refused + double(~isempty(strfind(failure.message, 'no band offset field')));
end
bad = junction;
bad.dipoles = struct('moment_D', 1, 'count_cm2', 1, 'separation_nm', 1);
try
    D3RP_interface_save([tempname, '.json'], bad);
catch failure
    refused = refused + double(~isempty(strfind(failure.message, 'separate')));
end
report_check('a band offset field and a dipole moment are refused', abs(refused - 2), 0);

fprintf('\n(b) fixed dipoles step the bands as a change of electron affinity\n');
drift = junction;
drift.dipoles = dipole;
drift.transport = struct('model', 'drift_diffusion');
run = D3RP_interface_conditions(placed, {material, wide}, {drift});
report_check('resolved, with no thermionic boundaries', double(~run.layer_interfaces_resolved) + double(isfield(run, 'heterojunction_thermionic_boundaries')), 0);
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
shifted = wide;
shifted.electron_affinity_eV = CHI + DCHI + step;
evalc('reference = KROGER.D3RP1D_TD(D3RP_material_conditions(plain, {material, shifted}), defects, rxns, [], [], options);');
P = result.prof(end);
R = reference.prof(end);
names = {'EC', 'EV', 'EFn', 'EFp'};
spread = 0;
for k = 1:numel(names)
    difference = P.(names{k}) - R.(names{k});
    spread = max(spread, max(difference) - min(difference));
end
report_check('EC, EV, EFn, EFp: one constant shift (eV)', spread, 1e-9);
carriers = max(abs(P.C(:, 1:2) - R.C(:, 1:2))./(abs(R.C(:, 1:2)) + 1e-30));
report_check('electron and hole densities (relative)', max(carriers(:)), 1e-8);
offset = run.layers(1).electron_affinity_eV - run.electron_affinity_eV;
report_check('affinity of p against n: -(DCHI + step) (eV)', abs(offset + DCHI + step), 1e-12);
reversed = drift;
reversed.materials = {'AB-wide', 'AB'};
flipped = D3RP_interface_conditions(placed, {material, wide}, {reversed});
shifted.electron_affinity_eV = CHI + DCHI - step;
other = D3RP_material_conditions(plain, {material, shifted});
difference = (flipped.layers(1).electron_affinity_eV - flipped.electron_affinity_eV) - (other.layers(1).electron_affinity_eV - other.electron_affinity_eV);
report_check('placed the other way round, the dipoles reverse (eV)', abs(difference), 1e-12);
fprintf('  EC at the front %.12e eV, psi at the front %.12e V (pyKROGER: the same to round-off)\n', P.EC(1), P.psi(1));
report_check('EC at the front against pyKROGER (eV)', abs(P.EC(1) - 3.9439750675213228), 1e-8);
report_check('psi at the front against pyKROGER (V)', abs(P.psi(1) - -1.5715945579195807), 1e-8);

fprintf('\n(c) thermionic transport and interface states go to the boundary\n');
timed = placed;
timed.steady_state = false;
with_states = junction;
with_states.states = state;
run = D3RP_interface_conditions(timed, {material, wide}, {with_states});
entries = D3RP_interface_states_entries(run);
report_check('thermionic emission across boundary 1', double(~isequal(run.heterojunction_thermionic_boundaries, 1)), 0);
report_check('one state entry at boundary 1, from the interface', double(numel(entries) ~= 1) + double(entries{1}.location ~= 1) + double(~strcmp(entries{1}.from_interface, JUNCTION)), 0);
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
density = result.interface_states.density_cm2(:, end);
fprintf('  state densities at 1 us %.12e, %.12e cm-2, psi at the front %.12e V (pyKROGER: the same to round-off)\n', density(1), density(2), result.prof(end).psi(1));
report_check('state densities against pyKROGER (relative to the total)', max(abs(density(:) - [9999999999.999994; 2.2077983885537833e-09]))/1e10, 1e-8);
report_check('psi at the front against pyKROGER (V)', abs(result.prof(end).psi(1) - -1.643975067521323), 1e-8);
direct = D3RP_material_conditions(plain, {material, wide});
direct.steady_state = false;
direct.heterojunction_thermionic_flag = 'On';
entry = state;
entry.location = 1;
direct.interface_defects = entry;
evalc('reference = KROGER.D3RP1D_TD(direct, defects, rxns, [], [], options);');
difference = max(abs(result.prof(end).psi(:) - reference.prof(end).psi(:))) + max(abs(result.prof(end).C(:) - reference.prof(end).C(:)));
report_check('the same as given in the conditions, bit for bit', difference, 0);
again = D3RP_interface_conditions(run, {material, wide}, {with_states});
report_check('built again, nothing is added twice', double(numel(D3RP_interface_states_entries(again)) ~= 1) + double(~isequal(again.heterojunction_thermionic_boundaries, 1)), 0);
stripped = D3RP_material_conditions(run, {material, wide});
report_check('D3RP_material_conditions removes what the interfaces added', double(isfield(stripped, 'interface_defects')) + double(isfield(stripped, 'heterojunction_thermionic_boundaries')), 0);

fprintf('\n(d) a contact interface\n');
contact = struct();
contact.name = 'Ni/AB';
contact.materials = {'Ni', 'AB'};
contact.dipoles = dipole;
named = plain;
named.layer_interfaces = struct('interface', 'Ni/AB', 'location', 'left');
run = D3RP_interface_conditions(named, {material, wide}, {contact});
faces = D3RP_interface_reactions_entries(run);
face = faces{1};
mismatch = double(~strcmp(face.location, 'left')) + double(~strcmp(face.from_interface, 'Ni/AB'));
species = face.sheet_species{1};
mismatch = mismatch + double(species.charge ~= 0) + double(species.initial_cm2 ~= COUNT) + double(species.dipole_separation_nm ~= LENGTH);
mismatch = mismatch + double(face.sites{1}.density_cm2 ~= COUNT) + double(species.dipole_eps_r ~= EPS_DIPOLE);
report_check('the dipoles are a dipole sheet species with all sites filled', mismatch, 0);
contact = rmfield(contact, 'dipoles');
contact.transport = struct('model', 'thermionic');
isRefused = false;
try
    D3RP_interface_conditions(named, {material, wide}, {contact});
catch failure
    isRefused = ~isempty(strfind(failure.message, 'needs a Schottky contact'));
end
report_check('thermionic transport needs a Schottky contact', double(~isRefused), 0);

fprintf('\n(e) the refusals\n');
wrong = junction;
wrong.materials = {'AB', 'XY'};
blocked = struct();
blocked.name = 'Ni/AB';
blocked.materials = {'Ni', 'AB'};
blocked.blocked_species = {'M_{i}^{+1}'};
backwards = plain;
backwards.layer_interfaces = struct('interface', JUNCTION, 'location', {{'n', 'p'}});
cases = {{placed, {wrong}, 'placed between layers of AB and AB-wide'}, {placed, {}, 'not among the interfaces given'}, {named, {blocked}, 'blocked_species is for an interface between two layers'}, {backwards, {junction}, 'not neighbours'}};
refused = 0;
for k = 1:numel(cases)
    test = cases{k};
    try
        D3RP_interface_conditions(test{1}, {material, wide}, test{2});
    catch failure
        refused = refused + double(~isempty(strfind(failure.message, test{3})));
    end
end
report_check('four refusals, each with its message', abs(refused - numel(cases)), 0);
unnamed = conditions;
unnamed.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND});
unnamed.layer_interfaces = placed.layer_interfaces;
refused = 0;
try
    D3RP_interface_conditions(unnamed, {}, {junction});
catch failure
    refused = refused + double(~isempty(strfind(failure.message, 'name no materials')));
end
try
    evalc('KROGER.D3RP1D_TD(unnamed, defects, rxns, [], [], options);');
catch failure
    refused = refused + double(~isempty(strfind(failure.message, 'D3RP_interface_conditions')));
end
report_check('layers with no materials; a run not built by D3RP_interface_conditions', abs(refused - 2), 0);

fprintf('\n(f) a problem with interface files, then the interface in memory\n');
folder = tempname;
mkdir(folder);
D3RP_material_save(fullfile(folder, 'AB.json'), material);
D3RP_material_save(fullfile(folder, 'AB-wide.json'), wide);
with_dipoles = junction;
with_dipoles.dipoles = dipole;
D3RP_interface_save(fullfile(folder, 'junction.json'), with_dipoles);
defects_db_save(fullfile(folder, 'defects.json'), defects, 'E42');
rxns_save(fullfile(folder, 'rxns.json'), rxns, 'E42');
base = placed;
base = rmfield(base, intersect(fieldnames(base), {'t_out', 'bias_times_s', 'bias_voltages_V', 'steady_state', 'bias_series_resistance_ohm'}));
stage = struct('name', 'steady', 'output_times_s', [1e-9, 1e-6], 'bias_times_s', 0, 'bias_voltages_V', 0, 'steady_state', true, 'bias_series_resistance_ohm', 0);
material_files = struct('AB', 'AB.json', 'AB_wide', 'AB-wide.json');
interface_files = struct('junction', 'junction.json');
problem = D3RP_problem_from_conditions(base, stage, 'defects.json', 'rxns.json', 'E42', '', material_files, interface_files);
report_check('the problem holds where the interfaces go', double(~isfield(problem, 'layer_interfaces')) + double(isfield(problem.other, 'layer_interfaces')), 0);
run_options = struct('accept_warnings', true);
evalc('results = D3RP_problem_run(problem, folder, fullfile(folder, ''run''), run_options);');
saved = load(fullfile(folder, 'run_stage1.mat'));
report_check('the saved file holds the interface used', double(numel(saved.interfaces) ~= 1) + double(~strcmp(saved.interfaces{1}.name, JUNCTION)), 0);
run_options.interfaces = {D3RP_interface_load(fullfile(folder, 'junction.json'))};
evalc('again = D3RP_problem_run(problem, folder, '''', run_options);');
report_check('the same interface in memory gives the same run', max(abs(again{1}.prof(end).psi - results{1}.prof(end).psi)), 0);
run_options.interfaces{1}.dipoles(1).count_cm2 = 2*COUNT;
evalc('changed = D3RP_problem_run(problem, folder, '''', run_options);');
report_check('a dipole count changed in memory reaches the run', double(max(abs(changed{1}.prof(end).psi - results{1}.prof(end).psi)) < 1e-6), 0);
record_file = fullfile(folder, 'results.json');
record_options = struct('accept_warnings', true);
evalc('record = D3RP_problem_run_results(problem, folder, record_file, record_options);');
report_check('the record holds the interface', double(numel(record.interfaces) ~= 1), 0);
loaded = D3RP_results_load(record_file);
repeat_options = struct('accept_warnings', true);
repeat_options.materials = loaded.materials;
repeat_options.interfaces = loaded.interfaces;
repeat_options.defects = loaded.defect_database;
repeat_options.rxns = loaded.reaction_database;
evalc('repeat = D3RP_problem_run_results(loaded.problem, folder, '''', repeat_options);');
report_check('the run repeated from the loaded record is the same (V)', max(abs(repeat.runs{1}.result.prof(end).psi(:) - record.runs{1}.result.prof(end).psi(:))), 0);
missing = problem;
missing.interface_files = struct('junction', 'nothing.json');
isRefused = false;
try
    evalc('D3RP_problem_run(missing, folder, '''', struct(''accept_warnings'', true));');
catch failure
    isRefused = ~isempty(strfind(failure.message, 'nothing.json'));
end
report_check('a missing interface file is an error of the checker', double(~isRefused), 0);
rmdir(folder, 's');

fprintf('\n(g) interface states follow the bands of their node\n');
twin = material;
twin.name = 'AB-twin';
named = plain;
named.steady_state = false;
named.layers(2).material = 'AB-twin';
named.layer_interfaces = struct('interface', 'AB/AB-twin', 'location', {{'p', 'n'}});
twin_interface = junction;
twin_interface.name = 'AB/AB-twin';
twin_interface.materials = {'AB', 'AB-twin'};
dense = state;
dense.sheet_density_cm2 = 1e11;
twin_interface.states = dense;
twin_interface.transport = struct('model', 'drift_diffusion');
run = D3RP_interface_conditions(named, {material, twin}, {twin_interface});
report_check('a band profile (of zero offsets)', double(isempty(run.layers(1).band_gap_eV)), 0);
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
one_material = conditions;
one_material.steady_state = false;
one_material.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND});
entry = dense;
entry.location = 1;
one_material.interface_defects = entry;
evalc('reference = KROGER.D3RP1D_TD(one_material, defects, rxns, [], [], options);');
report_check('the same potential as one material (V)', max(abs(result.prof(end).psi(:) - reference.prof(end).psi(:))), 1e-9);
a = result.interface_states.density_cm2(:);
b = reference.interface_states.density_cm2(:);
report_check('the same state densities (relative)', max(abs(a - b)./(abs(b) + 1)), 1e-7);

fprintf('\n(h) the transport of a contact from the interface file\n');
schottky = plain;
schottky.EFs_ref = {'Ev', 'bulk'};
schottky.EFs_left_eV = 1.0;
schottky.layer_interfaces = struct('interface', 'Ni/AB', 'location', 'left');
bare_contact = struct();
bare_contact.name = 'Ni/AB';
bare_contact.materials = {'Ni', 'AB'};
markers = {'contact_transport_fields_added', 'contact_transport_switch_before', 'layer_interfaces_resolved'};
models = {'thermionic', 'surface_velocity', 'equilibrium'};
mismatch = 0;
for m = 1:numel(models)
    with_transport = bare_contact;
    by_hand = schottky;
    if strcmp(models{m}, 'thermionic')
        with_transport.transport = struct('model', 'thermionic', 'richardson_A_cm2K2', 40, 'image_force_eps_r', 10);
        by_hand.schottky_thermionic_emission_contact = [true, false];
        by_hand.schottky_richardson_A_cm2K2 = 40;
        by_hand.schottky_ifl_eps_r = 10;
    elseif strcmp(models{m}, 'surface_velocity')
        with_transport.transport = struct('model', 'surface_velocity', 'surface_velocity_cm_s', [1e5, 0]);
        by_hand.carrier_surface_velocity_left_cm_s = [1e5, 0];
    else
        with_transport.transport = struct('model', 'equilibrium');
    end
    run = D3RP_interface_conditions(schottky, {material, wide}, {with_transport});
    expected = D3RP_interface_conditions(by_hand, {material, wide}, {bare_contact});
    again = D3RP_interface_conditions(run, {material, wide}, {with_transport});
    from_file = orderfields(rmfield(run, intersect(fieldnames(run), markers)));
    given = orderfields(rmfield(expected, intersect(fieldnames(expected), markers)));
    rebuilt = orderfields(rmfield(again, intersect(fieldnames(again), markers)));
    mismatch = mismatch + double(~isequaln(from_file, given)) + double(~isequaln(rebuilt, from_file));
end
report_check('thermionic, surface velocity, equilibrium: the same conditions as given by hand, and built again', mismatch, 0);
twice = schottky;
twice.schottky_thermionic_emission_contact = true;
twice_velocity = schottky;
twice_velocity.carrier_surface_velocity_left_cm_s = [1e5, 1e5];
differ = schottky;
differ.schottky_ifl_eps_r = 8;
between = struct('model', 'thermionic', 'image_force_eps_r', 10);
cases = {{twice, struct('model', 'thermionic'), 'give it in one place'}, {twice_velocity, struct('model', 'equilibrium'), 'give it in one place'}, {differ, struct('model', 'thermionic', 'image_force_eps_r', 10), 'differs from conditions.schottky_ifl_eps_r'}, {schottky, struct('model', 'surface_velocity'), 'needs surface_velocity_cm_s'}, {schottky, struct('model', 'equilibrium', 'image_force_eps_r', 10), 'belongs to the ''thermionic'' transport'}, {schottky, struct('model', 'thermionic', 'barrier_eV', 1), 'not a field of the transport'}, {schottky, struct('model', 'tunneling'), 'transport.model must be'}};
refused = 0;
for k = 1:numel(cases)
    test = cases{k};
    with_transport = bare_contact;
    with_transport.transport = test{2};
    try
        D3RP_interface_conditions(test{1}, {material, wide}, {with_transport});
    catch failure
        refused = refused + double(~isempty(strfind(failure.message, test{3})));
    end
end
with_transport = junction;
with_transport.transport = between;
try
    D3RP_interface_conditions(placed, {material, wide}, {with_transport});
catch failure
    refused = refused + double(~isempty(strfind(failure.message, 'with no other field')));
end
report_check('eight refusals, each with its message', abs(refused - numel(cases) - 1), 0);
same = differ;
with_transport = bare_contact;
with_transport.transport = struct('model', 'thermionic', 'image_force_eps_r', 8);
same = D3RP_interface_conditions(same, {material, wide}, {with_transport});
report_check('a value the conditions also give, the same, is kept there', double(same.schottky_ifl_eps_r ~= 8) + double(any(strcmp(same.contact_transport_fields_added, 'schottky_ifl_eps_r'))), 0);
off = schottky;
off.schottky_thermionic_emission_contact = false;
with_transport.transport = struct('model', 'thermionic', 'image_force_eps_r', 10);
run = D3RP_interface_conditions(off, {material, wide}, {with_transport});
restored = D3RP_interface_strip(run);
mismatch = double(~isequal(run.schottky_thermionic_emission_contact, [true, false])) + double(run.contact_transport_switch_before ~= false);
mismatch = mismatch + double(restored.schottky_thermionic_emission_contact ~= false) + double(isfield(restored, 'schottky_ifl_eps_r')) + double(isfield(restored, 'contact_transport_switch_before')) + double(isfield(restored, 'contact_transport_fields_added'));
report_check('the switch is on at the left contact only, and its earlier value comes back', mismatch, 0);
[errors, warnings] = D3RP_thermionic_contact_problems(run);
right_only = run;
right_only.schottky_thermionic_emission_contact = [false, true];
[~, right_warnings] = D3RP_thermionic_contact_problems(right_only);
bad = run;
bad.schottky_thermionic_emission_contact = [true, false, true];
bad_errors = D3RP_thermionic_contact_problems(bad);
mismatch = numel(errors) + numel(warnings) + double(D3RP_thermionic_contact_on(right_only, 'left')) + double(~D3RP_thermionic_contact_on(right_only));
mismatch = mismatch + double(numel(right_warnings) ~= 1 || isempty(strfind(right_warnings{1}, 'on at the right contact, which is not a Schottky contact')));
mismatch = mismatch + double(numel(bad_errors) ~= 1 || isempty(strfind(bad_errors{1}, '[left, right] pair')));
report_check('the switch pair: checked per contact', mismatch, 0);
pinned = schottky;
pinned.EFs_left_eV = 0.5;
pinned.bias_voltages_V = -0.2;
with_transport.transport = struct('model', 'thermionic', 'richardson_A_cm2K2', 36, 'image_force_eps_r', 10);
run = D3RP_interface_conditions(pinned, {material, wide}, {with_transport});
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
profile = result.prof(end);
fprintf('  psi at the front %.12e V, electrons and holes at the second node %.12e, %.12e cm-3 (pyKROGER: the same to round-off)\n', profile.psi(1), profile.C(2, 1), profile.C(2, 2));
report_check('psi at the front against pyKROGER (V)', abs(profile.psi(1) - -1.2630279142750194), 1e-8);
report_check('electrons and holes at the second node against pyKROGER (relative)', max(abs([profile.C(2, 1)/8.186498234863393e-08, profile.C(2, 2)/61575292343.80462] - 1)), 1e-7);
