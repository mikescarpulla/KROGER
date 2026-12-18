%% E40_material_files.m
% Material definition files and layers that name materials
% (D3RP/D3RP_material_*.m; off unless the layers name materials).  A
% material file (format "KROGER material 1", shared with pyKROGER) holds one
% material: its name and its properties with their conditions names.  A
% script loads it into a variable, may change its values in memory, and
% runs with it; each layer names its material (layers(k).material, or a
% pair {front, back} for a graded layer), and D3RP_material_conditions.m
% builds the conditions of the run.  The AB wafer, a p/n junction:
%   (a) a material file round-trips and is not overwritten
%   (b) a wafer of one material runs exactly as the same wafer without
%       materials
%   (c) a heterojunction of two materials gives the same bands, carriers and
%       potential steps as the same layers with layer band fields
%   (d) materials with their own temperature dependence: the band offsets at
%       500 K are those of the two materials at 500 K; the end values for
%       pyKROGER
%   (e) a graded layer and the refusals
%   (f) a problem with material files (problem.material_files), then the
%       same materials in memory, then one value changed in memory
%   (g) the results record (D3RP_problem_run_results.m): complete copies of
%       the problem, materials and databases, saved as one JSON file, and
%       the run repeated from the loaded record
% pyKROGER: tests/test_d3rp_material_files.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
NA = 1e17;
ND = 1e16;
CHI = 4.0;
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
fields = D3RP_material_fields();
plain = conditions;
plain = rmfield(plain, intersect(fieldnames(plain), fields.material));

fprintf('\n(a) a material file round-trips and is not overwritten\n');
file = [tempname, '.json'];
D3RP_material_save(file, material);
back = D3RP_material_load(file);
mismatch = 0;
for k = 1:numel(fields.material)
    field = fields.material{k};
    if isfield(material, field)
        a = material.(field);
        b = back.(field);
        if iscell(a) || ischar(a)
            mismatch = mismatch + double(~isequal(cellstr(a), cellstr(b)));
        else
            mismatch = mismatch + double(~isequaln(double(a(:)), double(b(:))));
        end
    end
end
report_check('every material field comes back the same', mismatch, 0);
isRefused = false;
try
    D3RP_material_save(file, material);
catch
    isRefused = true;
end
report_check('an existing file is not overwritten', double(~isRefused), 0);
D3RP_material_save(file, material, true);
delete(file);

fprintf('\n(b) a wafer of one material runs exactly as without materials\n');
without = conditions;
without.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND});
evalc('reference = KROGER.D3RP1D_TD(without, defects, rxns, [], [], options);');
named = plain;
named.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND}, 'material', {'AB', 'AB'});
run = D3RP_material_conditions(named, {material});
report_check('the run records the temperature of the layer bands', abs(run.layer_materials_T_K - 300), 0);
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
difference = max(abs(result.prof(end).C(:) - reference.prof(end).C(:))) + max(abs(result.prof(end).psi(:) - reference.prof(end).psi(:)));
report_check('the same concentrations and potential, bit for bit', difference, 0);

fprintf('\n(c) a heterojunction of two materials against layer band fields\n');
wide = material;
wide.name = 'AB-wide';
wide.electron_affinity_eV = CHI + 0.1;
wide.EgRef = parameters.band_gap_eV + 0.2;
wide.eps_r = 12;
wide.NcRef = 2*parameters.Nc_cm3;
banded = conditions;
banded.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND}, 'electron_affinity_eV', {[], CHI + 0.1}, 'band_gap_eV', {[], parameters.band_gap_eV + 0.2}, 'eps_r', {[], 12}, 'Nc_cm3', {[], 2*parameters.Nc_cm3});
evalc('reference = KROGER.D3RP1D_TD(banded, defects, rxns, [], [], options);');
named.layers(2).material = 'AB-wide';
evalc('result = KROGER.D3RP1D_TD(D3RP_material_conditions(named, {material, wide}), defects, rxns, [], [], options);');
P = result.prof(end);
R = reference.prof(end);
% the reference material is the n layer's: energies are measured from its
% bands, so the profiles agree up to one constant shift
shift = P.EC - R.EC;
report_check('conduction band: one constant shift (eV)', max(shift) - min(shift), 1e-9);
shift = P.EV - R.EV;
report_check('valence band: one constant shift (eV)', max(shift) - min(shift), 1e-9);
carriers = max(abs(P.C(:, 1:2) - R.C(:, 1:2))./(abs(R.C(:, 1:2)) + 1e-30));
report_check('electron and hole densities (relative)', max(carriers), 1e-8);
report_check('potential steps (V)', max(abs(diff(P.psi) - diff(R.psi))), 1e-9);

fprintf('\n(d) materials with their own temperature dependence, at 500 K\n');
hot = material;
hot.T_dep_bands_flag = 'On';
hot.Eg0 = 2.1;
hot.varshini_a = 5e-4;
hot.varshini_b = 300;
hot.EcT_fraction = 0.4;
other = hot;
other.name = 'AB-other';
other.Eg0 = 2.4;
other.varshini_a = 8e-4;
other.varshini_b = 400;
other.EcT_fraction = 0.6;
other.electron_affinity_eV = CHI - 0.2;
other.NvRef = 3*hot.NvRef;
warm = named;
warm.T_anneal = 500;
warm.layers(2).material = 'AB-other';
run = D3RP_material_conditions(warm, {hot, other});
a = D3RP_material_bands(hot, 500, run.kB);
b = D3RP_material_bands(other, 500, run.kB);
inputs = D3RP_layer_band_inputs(run);
dEc = -(inputs.electron_affinity_eV(1, 1) - inputs.material.electron_affinity_eV);
dEg = inputs.band_gap_eV(1, 1) - inputs.material.band_gap_eV;
report_check('conduction band offset = affinity difference at 500 K (eV)', abs(dEc + (a.electron_affinity_eV - b.electron_affinity_eV)), 1e-13);
report_check('gap difference at 500 K (eV)', abs(dEg - (a.band_gap_eV - b.band_gap_eV)), 1e-13);
evalc('result = KROGER.D3RP1D_TD(run, defects, rxns, [], [], options);');
P = result.prof(end);
fprintf('  EC at the front %.12e eV, psi at the front %.12e V, n at the back %.12e cm-3 (pyKROGER: the same to round-off)\n', P.EC(1), P.psi(1), P.C(end, 1));
report_check('EC at the front against pyKROGER (eV)', abs(P.EC(1) - 3.7176791328925582), 1e-8);
report_check('psi at the front against pyKROGER (V)', abs(P.psi(1) - -1.611893418606845), 1e-8);
stale = run;
stale.T_anneal = 600;
isRefused = false;
try
    evalc('KROGER.D3RP1D_TD(stale, defects, rxns, [], [], options);');
catch problem
    isRefused = ~isempty(strfind(problem.message, 'built for 500 K'));
end
report_check('another temperature needs the conditions built again', double(~isRefused), 0);
again = D3RP_material_conditions(stale, {hot, other});
report_check('and they are built again at 600 K', abs(again.layer_materials_T_K - 600), 0);

fprintf('\n(e) a graded layer and the refusals\n');
graded_wide = material;
graded_wide.name = 'AB-wide';
graded_wide.EgRef = parameters.band_gap_eV + 0.4;
graded = named;
graded.layers(1).material = {'AB-wide', 'AB'};
graded.layers(1).grading = 'linear';
graded.layers(2).material = 'AB';
run = D3RP_material_conditions(graded, {material, graded_wide});
report_check('the graded layer goes from the wide gap to the reference gap (eV)', max(abs(run.layers(1).band_gap_eV - [parameters.band_gap_eV + 0.4, parameters.band_gap_eV])), 1e-14);
report_check('the reference layer gets no band fields', numel(run.layers(2).band_gap_eV), 0);
cases = {'not among the materials', 'bands come from the material', 'one place', 'every layer does'};
refused = 0;
for k = 1:numel(cases)
    test = named;
    test.layers(2).material = 'AB';
    given = {material};
    if k == 1
        given = {};
    elseif k == 2
        test.layers(2).band_gap_eV = 3;
    elseif k == 3
        test.EgRef = 2;
    else
        test.layers(1).material = [];
    end
    try
        D3RP_material_conditions(test, given);
    catch problem
        refused = refused + double(~isempty(strfind(problem.message, cases{k})));
    end
end
report_check('four refusals, each with its message', abs(refused - numel(cases)), 0);
isRefused = false;
try
    evalc('KROGER.D3RP1D_TD(named, defects, rxns, [], [], options);');
catch problem
    isRefused = ~isempty(strfind(problem.message, 'D3RP_material_conditions'));
end
report_check('a solver refuses layers that name materials without D3RP_material_conditions', double(~isRefused), 0);

fprintf('\n(f) a problem with material files, then the materials in memory\n');
folder = tempname;
mkdir(folder);
wide = material;
wide.name = 'AB-wide';
wide.EgRef = parameters.band_gap_eV + 0.2;
D3RP_material_save(fullfile(folder, 'AB.json'), material);
D3RP_material_save(fullfile(folder, 'AB-wide.json'), wide);
defects_db_save(fullfile(folder, 'defects.json'), defects, 'E40');
rxns_save(fullfile(folder, 'rxns.json'), rxns, 'E40');
base = plain;
base.layers = struct('name', {'p', 'n'}, 'thickness_um', {1, 2}, 'acceptor_density_cm3', {NA, 0}, 'donor_density_cm3', {0, ND}, 'material', {'AB', 'AB-wide'});
base = rmfield(base, intersect(fieldnames(base), {'t_out', 'bias_times_s', 'bias_voltages_V', 'steady_state', 'bias_series_resistance_ohm'}));
stage = struct('name', 'steady', 'output_times_s', [1e-9, 1e-6], 'bias_times_s', 0, 'bias_voltages_V', 0, 'steady_state', true, 'bias_series_resistance_ohm', 0);
files = struct('AB', 'AB.json', 'AB_wide', 'AB-wide.json');
problem = D3RP_problem_from_conditions(base, stage, 'defects.json', 'rxns.json', 'E40', '', files);
run_options = struct('accept_warnings', true);
evalc('results = D3RP_problem_run(problem, folder, fullfile(folder, ''run''), run_options);');
saved = load(fullfile(folder, 'run_stage1.mat'));
report_check('the saved file holds the two materials used', abs(numel(saved.materials) - 2), 0);
run_options.materials = {D3RP_material_load(fullfile(folder, 'AB.json')), D3RP_material_load(fullfile(folder, 'AB-wide.json'))};
evalc('again = D3RP_problem_run(problem, folder, '''', run_options);');
report_check('the same materials in memory give the same run', max(abs(again{1}.prof(end).psi - results{1}.prof(end).psi)), 0);
run_options.materials{2}.EgRef = parameters.band_gap_eV + 0.3;
evalc('changed = D3RP_problem_run(problem, folder, '''', run_options);');
gap = changed{1}.prof(end).EC - changed{1}.prof(end).EV;
report_check('a value changed in memory reaches the run (eV)', abs(gap(end) - (parameters.band_gap_eV + 0.3)) + abs(gap(1) - parameters.band_gap_eV), 1e-12);

fprintf('\n(g) the results record, saved, loaded and run again\n');
record_file = fullfile(folder, 'results.json');
record_options = struct('accept_warnings', true);
evalc('record = D3RP_problem_run_results(problem, folder, record_file, record_options);');
report_check('the record holds the two materials and one run', abs(numel(record.materials) - 2) + abs(numel(record.runs) - 1), 0);
isRefused = false;
try
    evalc('D3RP_problem_run_results(problem, folder, record_file, record_options);');
catch
    isRefused = true;
end
report_check('an existing results file is not overwritten', double(~isRefused), 0);
loaded = D3RP_results_load(record_file);
repeat_options = struct('accept_warnings', true);
repeat_options.materials = loaded.materials;
repeat_options.defects = loaded.defect_database;
repeat_options.rxns = loaded.reaction_database;
evalc('again = D3RP_problem_run_results(loaded.problem, folder, '''', repeat_options);');
report_check('the run repeated from the loaded record is the same (V)', max(abs(again.runs{1}.result.prof(end).psi(:) - record.runs{1}.result.prof(end).psi(:))), 0);
rmdir(folder, 's');
