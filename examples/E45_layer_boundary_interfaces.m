%% E45_layer_boundary_interfaces.m
% Sheet species, reactions and crossing rules at a boundary between two
% layers: a conditions.interfaces entry with location k sits on the
% boundary between layers k and k+1 (D3RP/D3RP_interface_reactions_build.m).
% Its reactions name the bulk species of the front layer as X@front and
% those of the back layer as X@back, and blocked_species lists bulk species
% that cross the boundary only by those reactions.
% The problem: the hypothetical AB with two 5 um layers, the back layer's
% electron affinity 0.1 eV higher, at zero bias.  On the boundary, sites T
% (1e11 cm^-2) are neutral or hold a hole (T^{+1}); M_{i}^{+1} is blocked
% at the boundary and crosses it by a velocity reaction.
%   (a) the problem checker accepts the entry and refuses @face there
%   (b) T captures holes from the front layer only, the back layer only or
%       both: the holes of the two layers differ by the band offset and
%       each reaction takes its own side's bands, so the equilibrium is the
%       same; the currents stay continuous across the boundary in every run
%   (c) a fast crossing reaction moves M_{i}^{+1} as drift and diffusion
%       would; a slow one keeps each layer's amount
%   (d) MATLAB = Python
% pyKROGER: tests/test_d3rp_layer_boundary_interfaces.py

clear
clc
addpath(fullfile('..', 'core'))
addpath(fullfile('..', 'D3RP'))
parameters = D3RP_hypothetical_AB_parameters();
evalc('[conditions, defects, rxns] = D3RP_hypothetical_AB_setup(parameters);');
electron_affinity = 4.0;
offset = 0.1;
sites_cm2 = 1e11;
mobile = 'M_{i}^{+1}';
half = conditions.thickness_um/2;
conditions = rmfield(conditions, 'thickness_um');
conditions.EFs_ref = {'Ec', 'bulk'};
conditions.EFs_left_eV = 1.0;
conditions.surface_exchange_flag = 'Robin';
conditions.surface_velocity_cm_s = 0;
conditions.electron_affinity_eV = electron_affinity;
conditions.layers = struct('name', {'front', 'back'}, 'thickness_um', {half, half}, 'electron_affinity_eV', {[], electron_affinity + offset});
conditions.bias_times_s = 0;
conditions.bias_voltages_V = 0;
conditions.bias_series_resistance_ohm = 0;
conditions.device_area_cm2 = 1;
conditions.t_out = [1e-6, 1e-3, 1, 1e3];
options.accept_warnings = true;

junction = struct();
junction.name = 'junction';
junction.location = 1;
junction.sites = struct('name', 'T_site', 'density_cm2', sites_cm2);
neutral = struct('name', 'T^{0}', 'charge', 0, 'site', 'T_site', 'initial_cm2', sites_cm2);
charged = struct('name', 'T^{+1}', 'charge', 1, 'site', 'T_site', 'standard_energy_eV', 0);
junction.sheet_species = {neutral, charged};
frontCapture = struct('name', 'front capture', 'reactant_names', {{'T^{0}@sheet', 'h^{+}@front'}}, 'product_names', {{'T^{+1}@sheet'}}, 'rate_type', 'SRH', 'k0', 1e-15);
backCapture = frontCapture;
backCapture.name = 'back capture';
backCapture.reactant_names = {'T^{0}@sheet', 'h^{+}@back'};
crossing = struct('name', 'M crossing', 'reactant_names', {{[mobile, '@front']}}, 'product_names', {{[mobile, '@back']}}, 'rate_type', 'velocity', 'k0', 1e2);
junction.reactions = {frontCapture, backCapture, crossing};
junction.blocked_species = {mobile};

fprintf('\n(a) the problem checker\n');
checked = conditions;
checked.interfaces = {junction};
report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD', []);
errors = report.errors(~cellfun(@isempty, strfind(report.errors, 'interfaces')));
report_check('the checker accepts the boundary entry', numel(errors), 0);
wrong = junction;
wrongCrossing = crossing;
wrongCrossing.reactant_names = {[mobile, '@face']};
wrong.reactions = {frontCapture, backCapture, wrongCrossing};
checked.interfaces = {wrong};
report = D3RP_problem_check(checked, defects, rxns, 'D3RP1D_TD', []);
errors = report.errors(~cellfun(@isempty, strfind(report.errors, 'is for a face')));
report_check('the checker refuses @face between two layers', double(isempty(errors)), 0);

fprintf('\n(b) the same equilibrium from either side\n');
runs = cell(1, 4);
variants = {'front', 'back', 'both', 'slow'};
for k = 1:4
    entry = junction;
    if k == 1
        entry.reactions = {frontCapture, crossing};
    elseif k == 2
        entry.reactions = {backCapture, crossing};
    elseif k == 4
        slowCrossing = crossing;
        slowCrossing.k0 = 1e-12;
        entry.reactions = {frontCapture, backCapture, slowCrossing};
    end
    device = conditions;
    device.interfaces = {entry};
    evalc('runs{k} = KROGER.D3RP1D_TD(device, defects, rxns, [], [], options);');
    status = {runs{k}.checks.status};
    names = {runs{k}.checks.name};
    for c = 1:numel(names)
        if strcmp(names{c}, 'current continuity') || strcmp(names{c}, 'charge conservation')
            report_check(sprintf('%s: %s passes', variants{k}, names{c}), double(~strcmp(status{c}, 'pass')), 0);
        end
    end
end
sheet = zeros(2, 3);
for k = 1:3
    sheet(:, k) = runs{k}.interface_states.sheet_species_density_cm2(:, end);
end
fprintf('  T^{+1}: front %.6e, back %.6e, both %.6e cm^-2\n', sheet(2, 1), sheet(2, 2), sheet(2, 3));
report_check('the sites are conserved (rel.)', abs(sum(sheet(:, 1)) - sites_cm2)/sites_cm2, 1e-6);
report_check('back only gives the front-only densities (rel.)', max(abs(sheet(:, 2) - sheet(:, 1))./sheet(:, 1)), 1e-6);
report_check('both give the front-only densities (rel.)', max(abs(sheet(:, 3) - sheet(:, 1))./sheet(:, 1)), 1e-6);

fprintf('\n(c) the blocked species crosses only by the reaction\n');
both = runs{3};
slow = runs{4};
x = both.prof(end).x_um(:);
[~, boundary] = min(abs(x - half));
i = find(strcmp(both.names, mobile));
fast = both.prof(end).C(:, i);
fprintf('  %s at the boundary: front %.4e, back %.4e cm^-3\n', mobile, fast(boundary), fast(boundary + 1));
report_check('the band offset steps it across the boundary (front/back above 10)', double(~(fast(boundary)/fast(boundary + 1) > 10)), 0);
edges = [x(1); slow.prof(end).x_face_um(:); x(end)]*1e-4;
volume = diff(edges);
amountFirst = slow.prof(1).C(:, i);
amountLast = slow.prof(end).C(:, i);
frontChange = abs(volume(1:boundary)'*amountLast(1:boundary) - volume(1:boundary)'*amountFirst(1:boundary))/(volume(1:boundary)'*amountFirst(1:boundary));
backChange = abs(volume(boundary+1:end)'*amountLast(boundary+1:end) - volume(boundary+1:end)'*amountFirst(boundary+1:end))/(volume(boundary+1:end)'*amountFirst(boundary+1:end));
fprintf('  slow crossing: the front layer amount changes by %.2e, the back by %.2e (rel.)\n', frontChange, backChange);
report_check('the slow crossing keeps the front layer amount (rel.)', frontChange, 1e-5);
report_check('the slow crossing keeps the back layer amount (rel.)', backChange, 1e-5);

fprintf('\n(d) MATLAB = Python\n');
% pyKROGER (tests/test_d3rp_layer_boundary_interfaces.py) gives these for
% the run with both captures
python_T_plus = 28647400.80786133;
python_psi_boundary = 0.07260584515641831;
fprintf('  T^{+1} %.16g cm^-2, psi at the boundary %.16g\n', sheet(2, 3), both.prof(end).psi(boundary));
report_check('T^{+1} is that of pyKROGER (rel.)', abs(sheet(2, 3) - python_T_plus)/python_T_plus, 1e-8);
report_check('psi at the boundary is that of pyKROGER', abs(both.prof(end).psi(boundary) - python_psi_boundary), 1e-8);
