function rows = D3RP_solution_check_run(D3RP_sol, model, conditions, defects, bcL, bcR, tolerances)
% Post-run solution checks of a run of KROGER.D3RP1D or KROGER.D3RP1D_TD
% (called by D3RP_finish_result.m, which stores the table as
% D3RP_sol.checks and prints its summary; D3RP_solution_check.m re-checks a
% saved result).  Returns a pass/fail table: a struct array with one entry
% per check, fields name, status ('pass', 'fail', 'info' or 'not checked'),
% value, tolerance and detail.  A failed check is printed as a warning; the
% run is never stopped.
% Tolerances (optional): D3RP_solution_check_tolerances.m, the one place
% where they are set.  The checks:
%   Poisson residual      of the interior nodes, recomputed from psi and the
%                         concentrations, scaled as the solver scales it
%                         (units of kBT/q), largest over the output times
%   charge balance        |Q_total| / e*integral(|rho|), but at least the
%                         sheet charge eps*kBT/(q*thickness); the sheet charge
%                         of interface states inside the wafer counts in
%                         Q_bulk and in the Poisson residual of its node
%   element conservation  the change of each element in the interior nodes
%                         against the particles carried through the first
%                         and last face (sources, reactions, contacts) and
%                         those made inside by conditions.defect_generation
%                         (currents.generated), relative to the gross
%                         content (every species with |dm|, so that a
%                         Frenkel pair's cancelling interstitial and
%                         vacancy do not make the scale near zero)
%   charge conservation   the same with the charges q_i (the charge of
%                         interface states inside the wafer is part of the
%                         content); relative to the larger of the charge
%                         content and the one-way charge carried through the
%                         two faces so far (currents.gross_current_left/
%                         right), since the net transfers are known only to
%                         round-off of that
%   current continuity    spread of the total current between the faces,
%                         relative to the largest one-way current, but at
%                         least the displacement current that the Newton
%                         tolerance on the potential allows in the step
%                         (currents.continuity_error)
%   face current gap      info: |J_total(first face) - J_total(last face)|
%                         at the end (A/cm2), the smallest current the run
%                         resolves
%   tunneling: coupled vs post-processed
%                         with conditions.schottky_tunneling_feedback: the
%                         tunneling current of the solver against the
%                         post-processed one (schottky_leakage.J_tunnel) at
%                         the output times of low injection
%   external circuit      source voltage = device voltage + J*R_s, with J
%                         the total current through the first face (the
%                         current of the solver's circuit row); relative to
%                         the larger of max(|V_applied|, kBT/q) and R_s
%                         times the one-way current at the first face
%   contact conditions    Dirichlet species at their surface values and psi
%                         pinned at the faces at the output times after the
%                         start; with an interfacial layer at
%                         the left contact psi_1 is free and the surface
%                         values follow it; with dipole sheet species
%                         (conditions.interfaces) psi_1 is the contact value
%                         plus their potential step and the surface values
%                         follow it
%   concentrations        finite and >= 0
%   site occupancy        occupied fraction of each site type <= 1
%   detailed balance      |forward - backward| / (forward + backward) at the
%                         last output time; judged when
%                         conditions.expect_equilibrium is true (an
%                         equilibrium stage), otherwise info
%   quasi-Fermi levels    stored against recomputed from the concentrations
%   output times          every output time reached
%   step rejections, Newton failures, positivity retries per accepted step
% pyKROGER: pykroger.d3rp.solution_check.run_checks (same checks).
if nargin < 7 || isempty(tolerances)
    tolerances = D3RP_solution_check_tolerances();
end
rows = local_empty();
rows = [rows, local_check_poisson(D3RP_sol, model, conditions, tolerances)];
rows = [rows, local_check_conservation(D3RP_sol, model, conditions, defects, tolerances)];
rows = [rows, local_check_currents(D3RP_sol, conditions, tolerances)];
rows = [rows, local_check_tunneling(D3RP_sol, tolerances)];
rows = [rows, local_check_contacts(D3RP_sol, model, conditions, bcL, bcR, tolerances)];
rows = [rows, local_check_values(D3RP_sol, model, conditions, defects, tolerances)];
rows = [rows, local_check_detailed_balance(D3RP_sol, model, conditions, tolerances)];
rows = [rows, local_check_quasi_fermi_levels(D3RP_sol, model, conditions, tolerances)];
rows = [rows, local_check_steps(D3RP_sol, conditions, tolerances)];
end


function rows = local_empty()
rows = struct('name', {}, 'status', {}, 'value', {}, 'tolerance', {}, 'detail', {});
end


function row = local_row(name, status, value, tolerance, detail)
if nargin < 3
    value = NaN;
end
if nargin < 4
    tolerance = NaN;
end
if nargin < 5
    detail = '';
end
row = struct('name', name, 'status', status, 'value', double(value), 'tolerance', double(tolerance), 'detail', detail);
end


function row = local_judge(name, value, tolerance, detail)
status = 'fail';
if isfinite(value) && value <= tolerance
    status = 'pass';
end
row = local_row(name, status, value, tolerance, detail);
end


function [h, volume] = local_volumes(x)
% x: 1 x J node positions (cm)
h = diff(x);
volume = zeros(1, numel(x));
volume(1:end-1) = volume(1:end-1) + h/2;
volume(2:end) = volume(2:end) + h/2;
end


function charge = local_fixed_charge(conditions, x)
charge = zeros(1, numel(x));
layers = D3RP_layers(conditions);
if isempty(layers)
    return
end
nodes = D3RP_layer_nodes(layers, x);
charge = nodes.fixed_charge;
end


function rows = local_check_poisson(D3RP_sol, model, conditions, tolerances)
kT = conditions.kB*conditions.T_anneal;
e = conditions.q;
worst = 0;
balance = 0;
for k = 1:numel(D3RP_sol.prof)
    P = D3RP_sol.prof(k);
    x = reshape(P.x_um, 1, [])*1e-4;
    J = numel(x);
    if J < 3
        continue
    end
    [h, volume] = local_volumes(x);
    % permittivity of every face (the layers' own with position-dependent bands)
    epsilonkT = D3RP_face_permittivity(model, conditions, J - 1)*conditions.eps0*kT;
    phi = reshape(P.psi, 1, [])/kT;
    c = P.C';
    rho = model.q'*c + local_fixed_charge(conditions, x);
    dphi = diff(phi);
    residual = zeros(1, J);
    residual(1:J-1) = residual(1:J-1) - epsilonkT.*dphi./h;
    residual(2:J) = residual(2:J) + epsilonkT.*dphi./h;
    residual = residual - e*volume.*rho;
    residual = residual - e*local_interface_sheet(D3RP_sol, k, J, e);
    scale = [epsilonkT./h, 0] + [0, epsilonkT./h];
    worst = max(worst, max(abs(residual(2:J-1)./scale(2:J-1))));
    % the scale: the charge in the wafer, but at least the sheet charge that
    % changes the potential by kBT/q across the wafer, so that a nearly
    % neutral wafer does not divide round-off by round-off
    chargeScale = max(e*sum(abs(rho).*volume), min(epsilonkT)/(x(end) - x(1)));
    if isfield(D3RP_sol, 'Q_total')
        balance = max(balance, abs(D3RP_sol.Q_total(k))/chargeScale);
    end
end
rows = [local_judge('Poisson residual', worst, tolerances.poisson_residual_kT, 'interior nodes, units of kBT/q'), ...
    local_judge('charge balance', balance, tolerances.charge_balance, '|Q_total| / max(e*integral |rho| dx, eps*kBT/(q*L))')];
end


function sheet = local_interface_sheet(D3RP_sol, k, J, e)
% Sheet charge (units of e per cm^2) of the interface states at every node at
% output k (conditions.interface_defects), zeros without them.
sheet = zeros(1, J);
if ~isfield(D3RP_sol, 'interface_states') || isempty(D3RP_sol.interface_states)
    return
end
states = D3RP_sol.interface_states;
for entry = 1:numel(states.node)
    node = states.node(entry);
    sheet(node) = sheet(node) + states.charge_C_cm2(entry, k)/e;
end
end


function [found, transferLeft, transferRight] = local_transfer_at(currents, t)
% particles carried through the first and last face up to time t (1 x Ns)
found = false;
transferLeft = [];
transferRight = [];
times = currents.t(:);
if isempty(times)
    return
end
[~, k] = min(abs(times - t));
if abs(times(k) - t) > 1e-9*max(abs(t), 1e-30)
    return
end
found = true;
transferLeft = currents.transferred_left(k, :);
transferRight = currents.transferred_right(k, :);
if isfield(currents, 'generated')
    % the defects made inside (D3RP_defect_generation_setup.m) count as carried in
    transferLeft = transferLeft + currents.generated(k, :);
end
end


function [times, total] = local_gross_transfer(currents, e)
% the one-way charge (in units of e, cm^-2) carried through the first and
% last face up to each step, from currents.gross_current_left/right; empty
% when the run has no such record
times = [];
total = [];
if ~isfield(currents, 'gross_current_left')
    return
end
times = currents.t(:);
gross = (abs(currents.gross_current_left(:)) + abs(currents.gross_current_right(:)))/e;
steps = diff([0; times]);
total = cumsum(steps.*gross);
end


function rows = local_check_conservation(D3RP_sol, model, conditions, defects, tolerances)
names = {'element conservation', 'charge conservation'};
changedMesh = 0;
if isfield(D3RP_sol, 'nodes_inserted')
    changedMesh = changedMesh + sum(D3RP_sol.nodes_inserted(:));
end
if isfield(D3RP_sol, 'nodes_removed')
    changedMesh = changedMesh + sum(D3RP_sol.nodes_removed(:));
end
reason = '';
if changedMesh > 0
    reason = 'the mesh changed (surface growth)';
elseif isfield(model, 'precips_index')
    reason = 'precipitates';
elseif ~isfield(D3RP_sol, 'currents') || numel(D3RP_sol.prof) < 2
    reason = 'no accepted steps';
end
if ~isempty(reason)
    rows = [local_row(names{1}, 'not checked', NaN, NaN, reason), local_row(names{2}, 'not checked', NaN, NaN, reason)];
    return
end
P0 = D3RP_sol.prof(1);
x0 = reshape(P0.x_um, 1, [])*1e-4;
J = numel(x0);
[~, volume0] = local_volumes(x0);
interior = 2:J-1;
c0 = P0.C';
dm = model.dm;
q = model.q(:);
content0 = (dm'*c0(:, interior))*volume0(interior)';
% the gross content: every species counted with |dm| (an element whose
% species cancel, as a Frenkel pair's interstitial and vacancy, has a net
% content near zero, so the error is judged against this)
gross0 = (abs(dm)'*c0(:, interior))*volume0(interior)';
e = conditions.q;
sheet0 = local_interface_sheet(D3RP_sol, 1, J, e);
charge0 = q'*c0(:, interior)*volume0(interior)' + sum(sheet0(interior));
chargeScale = abs(q)'*c0(:, interior)*volume0(interior)';
elementError = 0;
worstElement = '';
chargeError = 0;
checked = 0;
[grossTimes, grossTotal] = local_gross_transfer(D3RP_sol.currents, e);
for k = 2:numel(D3RP_sol.prof)
    P = D3RP_sol.prof(k);
    x = reshape(P.x_um, 1, [])*1e-4;
    [found, transferLeft, transferRight] = local_transfer_at(D3RP_sol.currents, D3RP_sol.t(k));
    if ~found || numel(x) ~= J
        continue
    end
    checked = checked + 1;
    [~, volume] = local_volumes(x);
    c = P.C';
    netIn = (transferLeft - transferRight)';
    content = (dm'*c(:, interior))*volume(interior)';
    gross = (abs(dm)'*c(:, interior))*volume(interior)';
    largest = max(max(max(gross0, gross), abs(content0)), abs(dm'*netIn));
    largest = max(largest, abs(content));
    relative = abs(content - content0 - dm'*netIn)./max(largest, 1e-300);
    relative(largest < tolerances.conservation_floor_cm2) = 0;
    [largestError, index] = max(relative);
    if ~isempty(relative) && largestError > elementError
        elementError = largestError;
        worstElement = defects.element_names{index};
    end
    sheet = local_interface_sheet(D3RP_sol, k, J, e);
    charge = q'*c(:, interior)*volume(interior)' + sum(sheet(interior));
    chargeScale = max(chargeScale, abs(q)'*c(:, interior)*volume(interior)');
    % the one-way charge carried through the faces so far: the net
    % transfers are known only to round-off of it
    roundoffScale = 0;
    if ~isempty(grossTimes)
        [~, kStep] = min(abs(grossTimes - D3RP_sol.t(k)));
        roundoffScale = grossTotal(kStep);
    end
    chargeError = max(chargeError, abs(charge - charge0 - q'*netIn)/max([chargeScale, roundoffScale, 1e-300]));
end
if checked == 0
    rows = [local_row(names{1}, 'not checked', NaN, NaN, 'no step at the output times'), local_row(names{2}, 'not checked', NaN, NaN, 'no step at the output times')];
    return
end
detail = 'interior nodes';
if ~isempty(worstElement)
    detail = ['worst: ', worstElement];
end
rows = [local_judge(names{1}, elementError, tolerances.element_conservation, detail), ...
    local_judge(names{2}, chargeError, tolerances.charge_conservation, 'interior nodes')];
end


function rows = local_check_currents(D3RP_sol, conditions, tolerances)
hasSteps = isfield(D3RP_sol, 'currents') && ~isempty(D3RP_sol.currents.t);
if ~hasSteps
    rows = [local_row('current continuity', 'not checked', NaN, NaN, 'no accepted steps'), local_row('external circuit', 'not checked', NaN, NaN, 'no applied bias')];
    return
end
currents = D3RP_sol.currents;
rows = local_judge('current continuity', max(currents.continuity_error(:)), tolerances.current_continuity, 'spread of the total current between faces / one-way current');
currentLeft = sum(currents.J_species_left(end, :)) + currents.J_displacement_left(end);
if isfield(currents, 'J_tunneling_left')
    currentLeft = currentLeft + currents.J_tunneling_left(end);
end
if isfield(currents, 'J_trap_tunneling_left')
    currentLeft = currentLeft + currents.J_trap_tunneling_left(end);
end
currentRight = sum(currents.J_species_right(end, :)) + currents.J_displacement_right(end);
if isfield(currents, 'J_tunneling_right')
    currentRight = currentRight + currents.J_tunneling_right(end);
end
if isfield(currents, 'J_trap_tunneling_right')
    currentRight = currentRight + currents.J_trap_tunneling_right(end);
end
detail = sprintf('A/cm2 at the end, first face %.3g, last face %.3g; smaller currents are not resolved', currentLeft, currentRight);
rows(end+1) = local_row('face current gap', 'info', abs(currentLeft - currentRight), NaN, detail);
V = currents.V_applied(:);
known = isfinite(V);
if ~any(known)
    rows(end+1) = local_row('external circuit', 'not checked', NaN, NaN, 'no applied bias');
    return
end
kTq = conditions.kB*conditions.T_anneal;
resistance = D3RP_checked_series_resistance(conditions);
device = currents.V_device(:);
% the current of the circuit row: the total current through the first face
% (the mean over the faces carries the round-off of the large one-way
% currents at a heavily doped contact)
current = sum(currents.J_species_left, 2) + currents.J_displacement_left(:);
if isfield(currents, 'J_tunneling_left')
    current = current + currents.J_tunneling_left(:);
end
if isfield(currents, 'J_trap_tunneling_left')
    current = current + currents.J_trap_tunneling_left(:);
end
grossLeft = zeros(size(current));
if isfield(currents, 'gross_current_left')
    grossLeft = abs(currents.gross_current_left(:));
end
residual = abs(V(known) - device(known) - resistance*current(known));
scale = max(max(max(abs(V(known))), kTq), resistance*grossLeft(known));
rows(end+1) = local_judge('external circuit', max(residual./scale), tolerances.external_circuit, 'V_applied = V_device + J*R_s*area, J through the first face');
[area, areaGiven, areaMessage] = D3RP_device_area(conditions);
detail = 'cm2, from the problem';
if ~areaGiven
    detail = areaMessage;
end
rows(end+1) = local_row('device area', 'info', area, NaN, detail);
end


function rows = local_check_tunneling(D3RP_sol, tolerances)
% Tunneling feedback (conditions.schottky_tunneling_feedback): the coupled
% tunneling current against the post-processed one
% (D3RP_sol.schottky_leakage.J_tunnel) at the output times of low injection,
% where the backflow is below tunneling_low_injection of the forward part.
% With conditions.schottky_barriers: one row per barrier, against its entry
% of D3RP_sol.schottky_leakage_barriers.
rows = local_empty();
hasCurrents = isfield(D3RP_sol, 'currents') && isfield(D3RP_sol.currents, 'J_tunneling');
if ~hasCurrents
    return
end
currents = D3RP_sol.currents;
stepTimes = currents.t(:);
if ~isfield(currents, 'tunneling_barriers')
    leakage = [];
    if isfield(D3RP_sol, 'schottky_leakage')
        leakage = D3RP_sol.schottky_leakage;
    end
    rows = local_compare_tunneling('tunneling: coupled vs post-processed', stepTimes, -currents.J_tunneling(:), -currents.J_tunneling_forward(:), leakage, tolerances);
    return
end
posts = {};
if isfield(D3RP_sol, 'schottky_leakage_barriers')
    posts = D3RP_sol.schottky_leakage_barriers;
end
for k = 1:numel(currents.tunneling_barriers)
    barrierName = currents.tunneling_barriers{k};
    leakage = [];
    for p = 1:numel(posts)
        if strcmp(posts{p}.name, barrierName)
            leakage = posts{p};
        end
    end
    name = sprintf('tunneling: coupled vs post-processed (%s)', barrierName);
    rows(end+1) = local_compare_tunneling(name, stepTimes, currents.J_tunneling_from_metal(:, k), currents.J_tunneling_forward_from_metal(:, k), leakage, tolerances);
end
end


function row = local_compare_tunneling(name, stepTimes, coupled, forward, leakage, tolerances)
% One row of local_check_tunneling: the coupled current from the metal
% (coupled, its forward part forward, per step) against the post-processed
% leakage.J_tunnel at the output times of low injection.
if isempty(leakage)
    row = local_row(name, 'not checked', NaN, NaN, 'no post-processed Schottky leakage');
    return
end
leakTimes = leakage.t(:);
leakTunnel = leakage.J_tunnel(:);
worst = 0;
compared = 0;
for k = 1:numel(leakTimes)
    tk = leakTimes(k);
    post = leakTunnel(k);
    if tk <= 0 || ~isfinite(post) || post <= 0
        continue
    end
    [gap, j] = min(abs(stepTimes - tk));
    if gap > 1e-9*tk || forward(j) <= 0
        continue
    end
    if abs(coupled(j) - forward(j)) > tolerances.tunneling_low_injection*forward(j)
        continue
    end
    compared = compared + 1;
    worst = max(worst, abs(coupled(j) - post)/post);
end
if compared == 0
    row = local_row(name, 'not checked', NaN, NaN, 'no output time at low injection');
    return
end
row = local_judge(name, worst, tolerances.tunneling_coupled_vs_post, sprintf('largest relative difference over %d output times at low injection', compared));
end

function rows = local_check_contacts(D3RP_sol, model, conditions, bcL, bcR, tolerances)
kT = conditions.kB*conditions.T_anneal;
shift = conditions.solver.c_shift;
worst = 0;
isSymmetric = isfield(D3RP_sol, 'symmetric') && D3RP_sol.symmetric;
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
% an interfacial layer at the left contact (conditions.interface_defects):
% psi there is solved and the surface densities follow it
interfacial = isfield(D3RP_sol, 'interface_states') && ~isempty(D3RP_sol.interface_states) && D3RP_sol.interface_states.has_interfacial_layer;
% dipole sheet species (conditions.interfaces): psi at the first node steps
% by their potential and the surface densities follow psi
dipole = [];
if isfield(D3RP_sol, 'interface_states') && ~isempty(D3RP_sol.interface_states) && isfield(D3RP_sol.interface_states, 'dipole_step_V')
    dipole = D3RP_sol.interface_states.dipole_step_V(:);
end
dipolar = ~interfacial && ~isempty(dipole) && any(dipole ~= 0);
% dipole sheet species at the right face: psi there steps below the contact
% value by their potential, and the surface densities follow it
dipoleRight = [];
if isfield(D3RP_sol, 'interface_states') && ~isempty(D3RP_sol.interface_states) && isfield(D3RP_sol.interface_states, 'dipole_step_right_V')
    dipoleRight = D3RP_sol.interface_states.dipole_step_right_V(:);
end
vR = zeros(1, numel(D3RP_sol.prof));
if isfield(D3RP_sol, 'vR')
    vR = D3RP_sol.vR;
end
% the first profile is the state the run starts from (a start of another
% temperature keeps the contact values of its own run)
for k = 2:numel(D3RP_sol.prof)
    P = D3RP_sol.prof(k);
    c = P.C';
    psi = P.psi(:);
    J = numel(psi);
    faces = {bcL, 1, 0};
    stepRight = 0;
    if ~isSymmetric
        if k <= numel(dipoleRight)
            stepRight = dipoleRight(k)/kT;
        end
        faces(2, :) = {bcR, J, vR(k)/kT + stepRight};
    end
    for f = 1:size(faces, 1)
        bc = faces{f, 1};
        node = faces{f, 2};
        offset = faces{f, 3};
        dirichlet = bc.type(:) == 1;
        if any(dirichlet)
            surfaceValues = bc.c(:);
            if (interfacial || dipolar) && node == 1
                surfaceValues = surfaceValues.*exp(-model.q(:)*(psi(1)/kT - bc.phi));
            end
            if node == J && f == 2 && stepRight ~= 0
                surfaceValues = surfaceValues.*exp(model.q(:)*stepRight);
            end
            difference = log(c(dirichlet, node) + shift) - log(surfaceValues(dirichlet) + shift);
            worst = max(worst, max(abs(difference)));
        end
        isFree = (isEFFree || interfacial) && node == 1;
        if dipolar && node == 1 && k <= numel(dipole)
            offset = -dipole(k)/kT;
        end
        if ~isFree
            worst = max(worst, abs(psi(node)/kT - (bc.phi - offset)));
        end
    end
end
rows = local_judge('contact conditions', worst, tolerances.contact_conditions, 'Dirichlet species (ln c) and psi (kBT) at the faces');
end


function rows = local_check_values(D3RP_sol, model, conditions, defects, tolerances)
bad = 0;
occupancy = 0;
sites = [];
if isfield(conditions, 'num_sites')
    sites = conditions.num_sites(:)';
end
sitesUsed = [];
if isfield(defects, 'cs_num_each_site')
    sitesUsed = defects.cs_num_each_site;
end
code = model.code(:);
networkSpecies = model.Ns;
if isfield(model, 'Ns_network')
    networkSpecies = model.Ns_network;
end
onSites = find(code >= 1 & (1:model.Ns)' <= networkSpecies);
hasSites = ~isempty(sites) && ~isempty(sitesUsed) && ~isempty(onSites);
for k = 1:numel(D3RP_sol.prof)
    P = D3RP_sol.prof(k);
    C = P.C;
    bad = bad + sum(~isfinite(C(:))) + sum(C(:) < 0) + sum(~isfinite(P.psi(:)));
    if hasSites
        count = max(sitesUsed(code(onSites), 1:numel(sites)), 0);
        occupied = C(:, onSites)*count;
        valid = sites > 0;
        if any(valid)
            occupancy = max(occupancy, max(max(occupied(:, valid)./sites(valid))));
        end
    end
end
rows = local_judge('concentrations', bad, 0, 'entries not finite or negative');
if ~isempty(sites) && ~isempty(sitesUsed)
    rows(end+1) = local_judge('site occupancy', occupancy, tolerances.site_occupancy, 'largest occupied fraction of a site type');
else
    rows(end+1) = local_row('site occupancy', 'not checked', NaN, NaN, 'no site densities');
end
end


function rows = local_check_detailed_balance(D3RP_sol, model, conditions, tolerances)
if ~isfield(model, 'rx') || isempty(model.rx) || isempty(D3RP_sol.prof)
    rows = local_row('detailed balance', 'not checked', NaN, NaN, 'no reactions');
    return
end
P = D3RP_sol.prof(end);
c = max(P.C', 0);
lnc = log(max(c, 1e-300));
icar = model.icar;
delta = carrier_degeneracy(lnc(icar, :) - D3RP_node_lnN(model, icar), model.car_is_band, model.car_degen, conditions);
[forward, backward] = kinetic_reaction_rates(model.rx, c, lnc, delta);
% the backward rates follow the local bands of a layered wafer (D3RP_assemble.m)
shift = D3RP_node_shift(model, conditions.kB*conditions.T_anneal);
if ~isempty(shift) && ~isempty(backward)
    backward = backward.*exp(model.rx.S'*shift);
end
if isempty(forward)
    rows = local_row('detailed balance', 'not checked', NaN, NaN, 'no reactions');
    return
end
J = size(c, 2);
interior = 1:J;
if J > 2
    interior = 2:J-1;
end
total = forward(:, interior) + backward(:, interior);
net = abs(forward(:, interior) - backward(:, interior));
keep = total > tolerances.detailed_balance_rate_floor*max(total(:));
value = 0;
if any(keep(:))
    value = max(net(keep)./total(keep));
end
expectsEquilibrium = isfield(conditions, 'expect_equilibrium') && conditions.expect_equilibrium;
if expectsEquilibrium
    rows = local_judge('detailed balance', value, tolerances.detailed_balance, 'at the last output time');
else
    rows = local_row('detailed balance', 'info', value, tolerances.detailed_balance, 'at the last output time; judged with expect_equilibrium');
end
end


function rows = local_check_quasi_fermi_levels(D3RP_sol, model, conditions, tolerances)
kT = conditions.kB*conditions.T_anneal;
icar = model.icar;
worst = 0;
for k = 1:numel(D3RP_sol.prof)
    P = D3RP_sol.prof(k);
    c = P.C';
    psi = reshape(P.psi, 1, []);
    u = log(max(c(icar, :), 1e-300));
    xc = u - D3RP_node_lnN(model, icar);
    delta = carrier_degeneracy(xc, model.car_is_band, model.car_degen, conditions);
    levels = (D3RP_node_carrier_energies(model) - psi) + model.car_sgn.*(kT*(xc + delta));
    worst = max(worst, max(max(abs(levels - P.EF_carriers'))));
end
rows = local_judge('quasi-Fermi levels', worst, tolerances.quasi_fermi_levels_eV, 'stored against recomputed (eV)');
end


function rows = local_check_steps(D3RP_sol, conditions, tolerances)
outputTimes = sort(conditions.t_out(:))';
times = D3RP_sol.t(:)';
reached = numel(D3RP_sol.prof) - 1;
missing = numel(outputTimes) - reached;
sameTimes = numel(times) == numel(outputTimes) + 1 && all(abs(times(2:end) - outputTimes) <= 1e-12*abs(outputTimes));
if ~sameTimes
    missing = max(missing, 1);
end
rows = local_judge('output times', missing, 0, sprintf('%d of %d reached', reached, numel(outputTimes)));
steps = 1;
if isfield(D3RP_sol, 'nsteps')
    steps = max(D3RP_sol.nsteps, 1);
end
checks = {'step rejections', 'nrejected', tolerances.rejected_steps_per_step; ...
    'Newton failures', 'nfailed', tolerances.newton_failures_per_step; ...
    'positivity retries', 'n_positivity_retries', tolerances.positivity_retries_per_step};
for k = 1:size(checks, 1)
    count = 0;
    if isfield(D3RP_sol, checks{k, 2})
        count = D3RP_sol.(checks{k, 2});
    end
    rows(end+1) = local_judge(checks{k, 1}, count/steps, checks{k, 3}, sprintf('%d in %d accepted steps', count, steps));
end
end
