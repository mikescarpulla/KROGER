%% E41_layer_databases.m
% A defect database and a reaction database for each layer of a 1D wafer
% (D3RP/D3RP_layer_database_*.m; off unless the layers name databases).
% Each layer may name its databases (layers(k).defect_database and
% .reaction_database, names in a set of databases,
% D3RP_layer_database_set.m; a layer that names none uses the problem's
% database, the name '').  The species are the union by name over the
% layers' databases; a species a layer's database leaves out is held at
% zero there; where a layer's database gives a species another formation
% energy the difference enters the position-dependent shifts, so each layer
% keeps detailed balance with its own values.  The AB wafer, two 1 um layers:
%   (a) layers that use a copy of the problem's databases run exactly as
%       without layer databases
%   (b) a layer database that leaves the donor out: the donor is zero in
%       that layer; the end values for pyKROGER
%   (c) a layer database with the acceptor 0.2 eV deeper: the back face has
%       the bulk state of a wafer of that database alone; the end values for
%       pyKROGER
%   (d) the refusals: other charge states, other elements, a reaction that
%       differs, a name not in the set
%   (e) a mobile donor: 100 times its diffusion in one layer leaves the
%       steady state unchanged; left out of the back layer, it stays in the
%       front layer
%   (f) a problem whose layers name database files, the results record, and
%       the run repeated from the loaded record
%   (g) two databases for one material: the layers name them, a material
%       file that names one is refused
% pyKROGER: tests/test_d3rp_layer_databases.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
parameters.donor_mobility_cm2_Vs = 0;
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
conditions.layers = struct('name', {'front', 'back'}, 'thickness_um', {1, 1});
options.accept_warnings = true;
evalc('plain = KROGER.D3RP1D_TD(conditions, defects, rxns, [], [], options);');

fprintf('\n(a) layers that use a copy of the problem''s databases\n');
named = conditions;
named.layers(2).defect_database = 'copy';
named.layers(2).reaction_database = 'copy';
database_set = D3RP_layer_database_set({'', 'copy'}, {defects, defects}, {'', 'copy'}, {rxns, rxns});
evalc('result = KROGER.D3RP1D_TD(named, database_set, database_set, [], [], options);');
report_check('the potential is that of the run without them (V)', max(abs(result.prof(end).psi(:) - plain.prof(end).psi(:))), 1e-12);
report_check('the concentrations are those of the run without them (rel.)', max(max(abs(result.prof(end).C - plain.prof(end).C)./max(abs(plain.prof(end).C), 1e-30))), 1e-9);

fprintf('\n(b) a layer database that leaves the donor out\n');
named = conditions;
named.layers(2).defect_database = 'no donor';
database_set = D3RP_layer_database_set({'', 'no donor'}, {defects, defects_db_select(defects, {'X_{B}'})}, {''}, {rxns});
evalc('[union, union_rxns, info] = D3RP_layer_database_resolve(named, database_set, database_set);');
expected = {'X_{B}^{0}', 'X_{B}^{-1}', 'M_{i}^{+1}', 'M_{i}^{0}'};
report_check('the union: the back (reference) layer first, then the front', double(~isequal(reshape(union.cs_names, 1, []), expected)), 0);
evalc('result = KROGER.D3RP1D_TD(named, database_set, database_set, [], [], options);');
x = result.prof(end).x_um(:);
donor = [find(strcmp(result.names, 'M_{i}^{+1}')), find(strcmp(result.names, 'M_{i}^{0}'))];
report_check('the donor is zero in the back layer (cm-3)', max(max(result.prof(end).C(x > 1, donor))), 0);
report_check('the donor is in the front layer (min > 1e15 cm-3)', double(min(result.prof(end).C(x < 0.9, donor(1))) <= 1e15), 0);
% pyKROGER (tests/test_d3rp_layer_databases.py) gives these end values
python_psi0 = 0.059527513402102265;
python_donor_first = 9000000000000034.0;
report_check('psi at the front face is that of pyKROGER (V)', abs(result.prof(end).psi(1) - python_psi0), 1e-9);
report_check('the donor at the front face is that of pyKROGER (rel.)', abs(result.prof(end).C(1, donor(1))/python_donor_first - 1), 1e-8);

fprintf('\n(c) a layer database with the acceptor 0.2 eV deeper\n');
deeper = defects;
acceptor = find(strcmp(defects.cs_names, 'X_{B}^{-1}'));
deeper.cs_Eform(acceptor) = deeper.cs_Eform(acceptor) + 0.2;
named = conditions;
named.layers(2).defect_database = 'deeper';
database_set = D3RP_layer_database_set({'', 'deeper'}, {defects, deeper}, {''}, {rxns});
evalc('result = KROGER.D3RP1D_TD(named, database_set, database_set, [], [], options);');
evalc('alone = KROGER.D3RP1D_TD(conditions, deeper, rxns, [], [], options);');
report_check('the back face is the bulk of a wafer of that database (rel.)', max(abs(result.prof(end).C(end, :)./max(alone.prof(end).C(end, :), 1e-30) - 1)), 1e-6);
ionized = find(strcmp(result.names, 'X_{B}^{-1}'));
report_check('the front face is the bulk of the problem''s database (rel.)', abs(result.prof(end).C(1, ionized)/plain.prof(end).C(1, ionized) - 1), 1e-3);
report_check('fewer acceptors are ionized where they are deeper', double(result.prof(end).C(1, ionized) <= 1.05*result.prof(end).C(end, ionized)), 0);
python_psi0 = -0.07044540238524633;
python_first = 9993134488249572.0;
python_last = 9065099442749544.0;
report_check('the mesh has the nodes of pyKROGER (189)', abs(numel(result.prof(end).psi) - 189), 0);
report_check('psi at the front face is that of pyKROGER (V)', abs(result.prof(end).psi(1) - python_psi0), 1e-9);
report_check('the ionized acceptor at both faces is that of pyKROGER (rel.)', max(abs([result.prof(end).C(1, ionized)/python_first, result.prof(end).C(end, ionized)/python_last] - 1)), 1e-8);

fprintf('\n(d) the refusals\n');
named = conditions;
named.layers(2).defect_database = 'other';
named.layers(2).reaction_database = 'other';
fewer_states = defects;
fewer_states.cs_names{4} = 'M_{i}^{+2}';
messages = {};
refusals = {database_set, database_set, database_set, database_set};
refusals{1} = D3RP_layer_database_set({'', 'other'}, {defects, fewer_states}, {'', 'other'}, {rxns, rxns});
other_elements = defects;
other_elements.element_names = {'A', 'B', 'X', 'N'};
refusals{2} = D3RP_layer_database_set({'', 'other'}, {defects, other_elements}, {'', 'other'}, {rxns, rxns});
other_rxns = rxns;
other_rxns.sigma = 10*other_rxns.sigma;
refusals{3} = D3RP_layer_database_set({'', 'other'}, {defects, defects}, {'', 'other'}, {rxns, other_rxns});
refusals{4} = D3RP_layer_database_set({''}, {defects}, {''}, {rxns});
expected = {'same charge states', 'same elements', 'differs', 'not in the set'};
for k = 1:numel(refusals)
    message = '';
    try
        evalc('D3RP_layer_database_resolve(named, refusals{k}, refusals{k});');
    catch failure
        message = failure.message;
    end
    report_check(sprintf('refused: %s', expected{k}), double(isempty(strfind(message, expected{k}))), 0);
end

fprintf('\n(e) a mobile donor\n');
mobile_parameters = parameters;
mobile_parameters.donor_mobility_cm2_Vs = 10;
evalc('[mobile_conditions, mobile_defects, mobile_rxns] = D3RP_hypothetical_AB_setup(mobile_parameters);');
copied = {'mesh_hmax_um', 't_out', 'layers', 'EFs_ref', 'carrier_vsat_cm_s', 'carrier_vsat_beta', 'bias_series_resistance_ohm', 'device_area_cm2', 'steady_state', 'bias_times_s', 'bias_voltages_V'};
for k = 1:numel(copied)
    mobile_conditions.(copied{k}) = conditions.(copied{k});
end
mobile_conditions = rmfield(mobile_conditions, 'thickness_um');
evalc('same = KROGER.D3RP1D_TD(mobile_conditions, mobile_defects, mobile_rxns, [], [], options);');
faster = mobile_defects;
faster.cs_Do = 100*faster.cs_Do;
named = mobile_conditions;
named.layers(1).defect_database = 'faster';
database_set = D3RP_layer_database_set({'', 'faster'}, {mobile_defects, faster}, {''}, {mobile_rxns});
evalc('result = KROGER.D3RP1D_TD(named, database_set, database_set, [], [], options);');
report_check('100 times the diffusion in the front layer: the same steady state (V)', max(abs(result.prof(end).psi(:) - same.prof(end).psi(:))), 1e-9);
named = mobile_conditions;
named.layers(2).defect_database = 'no donor';
database_set = D3RP_layer_database_set({'', 'no donor'}, {mobile_defects, defects_db_select(mobile_defects, {'X_{B}'})}, {''}, {mobile_rxns});
evalc('result = KROGER.D3RP1D_TD(named, database_set, database_set, [], [], options);');
x = result.prof(end).x_um(:);
donor = find(strcmp(result.names, 'M_{i}^{+1}'));
report_check('left out of the back layer, the mobile donor is zero there (cm-3)', max(result.prof(end).C(x > 1, donor)), 0);
report_check('and stays in the front layer (min > 1e14 cm-3)', double(min(result.prof(end).C(x < 0.9, donor)) <= 1e14), 0);

fprintf('\n(f) a problem whose layers name database files, and the results record\n');
folder = tempname;
mkdir(folder);
defects_db_save(fullfile(folder, 'defects.json'), defects, 'E41');
defects_db_save(fullfile(folder, 'no_donor.json'), defects_db_select(defects, {'X_{B}'}), 'E41');
rxns_save(fullfile(folder, 'rxns.json'), rxns, 'E41');
base = conditions;
base.layers(1).defect_database = 'no_donor.json';
base = rmfield(base, intersect(fieldnames(base), {'t_out', 'bias_times_s', 'bias_voltages_V', 'steady_state', 'bias_series_resistance_ohm'}));
stage = struct('name', 'steady', 'output_times_s', [1e-9, 1e-6], 'bias_times_s', 0, 'bias_voltages_V', 0, 'steady_state', true, 'bias_series_resistance_ohm', 0);
problem = D3RP_problem_from_conditions(base, stage, 'defects.json', 'rxns.json', 'E41');
record_file = fullfile(folder, 'results.json');
record_options = struct('accept_warnings', true);
evalc('record = D3RP_problem_run_results(problem, folder, record_file, record_options);');
report_check('the record holds the set of databases the layers use', double(~D3RP_is_layer_database_set(record.defect_database)) + double(~isequal(record.defect_database.defect_names, {'', 'no_donor.json'})), 0);
profile = record.runs{1}.result.prof(end);
donor = find(strcmp(record.runs{1}.result.names, 'M_{i}^{+1}'));
report_check('the donor is zero in the front layer, whose database leaves it out (cm-3)', max(profile.C(profile.x_um(:) < 1, donor)), 0);
missing = problem;
missing.layers(2).reaction_database = 'missing.json';
report = D3RP_problem_check_files(missing, folder);
report_check('a database file a layer names that does not exist is an error', double(isempty(strfind(strjoin(report.errors, ' '), 'missing.json'))), 0);
loaded = D3RP_results_load(record_file);
repeat_options = struct('accept_warnings', true);
repeat_options.defects = loaded.defect_database;
repeat_options.rxns = loaded.reaction_database;
evalc('again = D3RP_problem_run_results(loaded.problem, folder, '''', repeat_options);');
report_check('the run repeated from the loaded record is the same (V)', max(abs(again.runs{1}.result.prof(end).psi(:) - profile.psi(:))), 0);
rmdir(folder, 's');

fprintf('\n(g) two databases for one material: the layers name them\n');
material = D3RP_material_from_conditions(conditions, 'AB', 'hypothetical AB');
folder = tempname;
mkdir(folder);
named_database = material;
named_database.defect_database = 'no_donor.json';
message = '';
try
    D3RP_material_save(fullfile(folder, 'AB with database.json'), named_database);
catch failure
    message = failure.message;
end
report_check('saving a material that names a database is refused', double(isempty(strfind(message, 'name the databases on the layer'))), 0);
D3RP_material_save(fullfile(folder, 'AB.json'), material);
raw = kroger_json_read(fullfile(folder, 'AB.json'));
raw.reaction_database = 'rxns.json';
kroger_json_write(fullfile(folder, 'old AB.json'), raw);
message = '';
try
    D3RP_material_load(fullfile(folder, 'old AB.json'));
catch failure
    message = failure.message;
end
report_check('loading a material file that names a database is refused', double(isempty(strfind(message, 'a material names no database'))), 0);
rmdir(folder, 's');
fields = D3RP_material_fields();
named = rmfield(conditions, intersect(fieldnames(conditions), fields.material));
named.layers(1).material = 'AB';
named.layers(2).material = 'AB';
named.layers(1).defect_database = '';
named.layers(2).defect_database = 'no_donor.json';
run_conditions = D3RP_material_conditions(named, {material});
[defect_names, rxns_names] = D3RP_layer_database_names(run_conditions);
report_check('the back layer uses the database it names', double(~isequal(defect_names, {'', 'no_donor.json'})), 0);
message = '';
try
    evalc('D3RP_layer_database_resolve(run_conditions, defects, rxns);');
catch failure
    message = failure.message;
end
report_check('a run without the set of databases is refused', double(isempty(strfind(message, 'pass the set'))), 0);
database_set = D3RP_layer_database_set({'', 'no_donor.json'}, {defects, defects_db_select(defects, {'X_{B}'})}, {''}, {rxns});
evalc('result = KROGER.D3RP1D_TD(run_conditions, database_set, database_set, [], [], options);');
donor = find(strcmp(result.names, 'M_{i}^{+1}'));
report_check('the donor is zero in the back layer (cm-3)', max(result.prof(end).C(result.prof(end).x_um(:) > 1, donor)), 0);
folder = tempname;
mkdir(folder);
defects_db_save(fullfile(folder, 'defects.json'), defects, 'E41');
defects_db_save(fullfile(folder, 'no_donor.json'), defects_db_select(defects, {'X_{B}'}), 'E41');
rxns_save(fullfile(folder, 'rxns.json'), rxns, 'E41');
named = rmfield(named, intersect(fieldnames(named), {'t_out', 'bias_times_s', 'bias_voltages_V', 'steady_state', 'bias_series_resistance_ohm'}));
problem = D3RP_problem_from_conditions(named, stage, 'defects.json', 'rxns.json', 'E41');
record_options = struct('accept_warnings', true);
record_options.materials = {material};
evalc('record = D3RP_problem_run_results(problem, folder, '''', record_options);');
report_check('in a problem the set comes from the files', double(~isequal(record.defect_database.defect_names, {'', 'no_donor.json'})), 0);
report_check('and the run is the same (V)', max(abs(record.runs{1}.result.prof(end).psi(:) - result.prof(end).psi(:))), 0);
rmdir(folder, 's');
