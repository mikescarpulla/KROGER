function sol = D3RP_transient(model, conditions, defects, mesh, bcL, bcR, Y0, drives)
% Isothermal time integration of the coupled drift-diffusion-reaction-
% Poisson system of KROGER.D3RP1D and KROGER.D3RP1D_TD.
% drives (optional struct): bias (D3RP_bias_settings.m, or empty), light
% (D3RP_light_settings.m, or empty) and vR0 (initial vR, units of kBT);
% optional interface (the interface states, D3RP_interface_states_build.m)
% with Z0, their starting shifted-log sheet densities ln(n + c0).
%  - variable-step BDF2 (BDF1 for the first step, after a mesh change, or
%    after repeated Newton failures)
%  - damped Newton iterations on (psi/kBT, ln c) with a sparse direct solver
%  - local error control on ln(c) (weighted by c/(c+atol)) and psi/kBT using
%    the predictor-corrector difference
%  - output stored exactly at conditions.t_out
%  - surface growth: for the element conditions.growth_element (e.g. Ga in
%    Ga2O3), the net flux into each surface (from the discrete balance at the
%    surface node) is accumulated; those atoms form new crystal with the
%    other elements from the ambient, so the surface advances by dN/n, with
%    n = sum(conditions.num_sites(conditions.growth_element_sites)) the
%    density of that element in the host.  With conditions.surface_growth_flag
%    = 'On' new surface nodes (in equilibrium with the ambient, without the
%    species that cannot exchange) are added to the mesh as the surface
%    advances, or surface nodes removed if it recedes (their non-exchanging
%    species, e.g. dopants, are kept in the crystal).  Without growth_element
%    the bookkeeping is empty and the surfaces do not move.
%  - currents: after every accepted step the conduction current density of
%    every species (e*q_i*Flux_i) and the displacement current (BDF
%    derivative of eps*E, the same formula as the species balances, so the
%    total current is the same at every face) are recorded at the two
%    outermost faces, with the face profiles at the output times
%  - applied bias (drives.bias, KROGER.D3RP1D_TD): the floating-potential row
%    becomes the external circuit vR = (V(t) - R_s*J)/kBT; the steps land on
%    the breakpoints of V(t) and are limited to a voltage change bias.dV_max
%  - light (drives.light, D3RP_light_settings.m): electron-hole pair
%    generation in every control volume at the end of the step; the steps
%    land on the breakpoints of the intensity and are limited to an intensity
%    change light.dfactor_max
%  - defect generation (conditions.defect_generation,
%    D3RP_defect_generation_setup.m): a source of chosen species in every
%    control volume at the end of the step; the steps land on the times of
%    its table and are limited to a change defect_generation_dfactor_max of
%    each factor; currents.generated holds the particles made in the interior
%    nodes (BDF formula of the steps), and the totals of the fixed elements
%    grow by what the sources made
%  - after a step (jump) of the voltage, the light or a defect source the
%    BDF history is restarted (BDF1, no extrapolation across the jump)
%  - option conditions.solver.current_step_control (default false): the
%    terminal current controls the step too, its local error being the
%    difference from its extrapolation over the accepted steps since the last
%    history restart, scaled by rtol*(|J| + current_atol_A_cm2)
%  - tunneling feedback (conditions.schottky_tunneling_feedback, full wafer):
%    the carriers that tunnel through each Schottky barrier
%    (conditions.schottky_barriers, D3RP_barrier_make.m; default the
%    electrons at the left contact) enter the carrier's balance at their exit
%    points (D3RP_schottky_tunneling_source.m); the energy floor of each
%    source is found from the accepted state at the start of each step and
%    held fixed during it (with conditions.solver.tunneling_floor_hold, default
%    false, the floor of the step before is kept while it is still good,
%    D3RP_schottky_tunneling_floor_hold.m), and the tunneled carriers' face current is part of
%    the total current; the currents then hold J_tunneling (the net tunneling
%    current of all barriers as a charge current along +x; for the left
%    electrons -e times the electrons from the metal), J_tunneling_forward
%    (its metal-to-semiconductor part alone), J_tunneling_left (its share at
%    the first face) and, with a right barrier, J_tunneling_right (at the
%    last face), and J_faces J_tunneling.  With conditions.schottky_barriers
%    set, the currents also hold tunneling_barriers (the names) and
%    J_tunneling_from_metal and J_tunneling_forward_from_metal (steps x
%    barriers: e times the carriers from each metal, net and forward)
%  - trap-assisted tunneling (conditions.schottky_trap_tunneling_reactions,
%    full wafer, D3RP_trap_tunneling_terms.m): traps near a contact exchange
%    carriers with its metal (electron captures at an electron barrier, hole
%    captures at a hole barrier); their face current is part of the total
%    current, and the currents hold J_trap_tunneling (the exchange current
%    along +x; for the left electrons -e times the electrons from the metal
%    into the traps beyond the contact node: the part of the current that
%    crosses the first face; the traps at the contact node exchange with
%    the metal in a loop that crosses no face),
%    J_trap_tunneling_left (its share at the first face) and,
%    with a right barrier, J_trap_tunneling_right, and J_faces
%    J_trap_tunneling.  Field
%    enhancement (conditions.trap_field_enhancement_reactions,
%    D3RP_field_enhancement_factor.m) raises the rates of chosen capture
%    reactions with the field (Hurkx)
if nargin < 8
    drives = struct('bias', [], 'light', [], 'vR0', 0);
end
hasBias = ~isempty(drives.bias);
hasLight = ~isempty(drives.light);
% generation of defects during the stage (D3RP_defect_generation_setup.m)
defectSource = D3RP_defect_generation_setup(model, conditions);
hasDefectSource = ~isempty(defectSource);
hasInterface = isfield(drives, 'interface') && ~isempty(drives.interface);
interface = [];
if hasInterface
    interface = drives.interface;
end
sv = conditions.solver;
Ns = model.Ns;
nv = Ns + 1;
floating = ~mesh.symmetric;
hasRight = ~mesh.symmetric;
dmG = zeros(Ns, 1);
nG = 1;
hasGrowthEl = isfield(conditions, 'growth_element') && ~isempty(conditions.growth_element);
if hasGrowthEl
    iGr = find(strcmp(defects.element_names, conditions.growth_element));
    dmG = model.dm(:, iGr);
    nG = sum(conditions.num_sites(conditions.growth_element_sites));
end
growOn = strcmp(conditions.surface_growth_flag, 'On') && hasGrowthEl;
h_ins = conditions.mesh_h0_nm*1e-7;

% convert ln(c) to the shifted-log variables w = ln(c + c0)
c0 = conditions.solver.c_shift;
wmin = log(c0);
Y0(2:end, :) = log(exp(Y0(2:end, :)) + c0);
y = Y0(:);
if hasInterface
    if mesh.symmetric
        error('D3RP_transient: interface states need the full wafer (no symmetry)')
    end
    y = [y; drives.Z0(:)];
end
if floating
    y = [y; drives.vR0];
end
if hasBias && ~floating
    error('D3RP_transient: an applied bias needs the full wafer (no symmetry)')
end
kT = conditions.kB*conditions.T_anneal;
e = conditions.q;
q = model.q;
% the displacement current that the Newton tolerance on the potential
% (newton_tol_phi, units of kBT/q) allows across the wafer is
% continuity_floor/dt: a spread of the total current below it is not
% resolved by the solver, and continuity_error is relative to the larger of
% it and the one-way current
continuity_floor = conditions.eps_r*conditions.eps0*kT*sv.newton_tol_phi/(mesh.x(end) - mesh.x(1));

t_out = sort(conditions.t_out(:)');
t_end = t_out(end);
nout = numel(t_out);
Yc = cell(1, nout + 1);
Xc = cell(1, nout + 1);
Yc{1} = y;
Xc{1} = mesh.x;
tout_all = [0 t_out];
iout = 1;
% step targets: the output times and the breakpoints of the bias and the light
breakpoints = zeros(1, 0);
jumpTimes = zeros(1, 0);
if hasBias
    breakpoints = [breakpoints, drives.bias.breakpoints];
    jumpTimes = [jumpTimes, drives.bias.jump_times];
end
if hasLight
    breakpoints = [breakpoints, drives.light.breakpoints];
    jumpTimes = [jumpTimes, drives.light.jump_times];
    generationSpecies = [model.ie, model.ih];
end
if hasDefectSource
    breakpoints = [breakpoints, defectSource.breakpoints];
    jumpTimes = [jumpTimes, defectSource.jump_times];
end
breakpoints = breakpoints(breakpoints > 0 & breakpoints < t_end*(1 - 1e-12));
% a breakpoint within round-off of an output time is that output time
distinct = false(size(breakpoints));
for kb = 1:numel(breakpoints)
    distinct(kb) = min(abs(t_out - breakpoints(kb))) > 1e-12*breakpoints(kb);
end
tStops = unique([t_out, breakpoints(distinct)]);
stopIsOutput = false(size(tStops));
for ks = 1:numel(tStops)
    stopIsOutput(ks) = min(abs(t_out - tStops(ks))) <= 1e-12*max(tStops(ks), 1e-30);
end
iStop = 1;

[th_hist, yh_hist, ch_hist, Dh_hist, Dfaces_hist, ih_hist] = local_reset_history(0, y, model, conditions, mesh, bcL, bcR, interface);
% terminal current of each history point (NaN where unknown: at a restart)
Jh_hist = NaN;
Sh_hist = NaN;
currentControl = isfield(sv, 'current_step_control') && logical(sv.current_step_control);
currentAtol = 1e-12;
if isfield(sv, 'current_atol_A_cm2')
    currentAtol = sv.current_atol_A_cm2;
end
% tunneling feedback: field emission through every Schottky barrier
% (D3RP_barrier_list.m: conditions.schottky_barriers, default the electrons
% at the left contact), each from the Fermi level of its contact's metal
tunnelingFeedback = floating && isfield(conditions, 'schottky_tunneling_feedback') && logical(conditions.schottky_tunneling_feedback);
barriers = {};
if tunnelingFeedback
    barriers = D3RP_barrier_list(model, conditions);
end
% conditions.solver.tunneling_floor_hold (default false): each barrier's
% energy floor is kept from step to step while it is still good, so that the
% source does not jump at the start of every step
holdFloor = isfield(sv, 'tunneling_floor_hold') && logical(sv.tunneling_floor_hold);
heldFloors = cell(1, numel(barriers));
% trap-assisted tunneling (D3RP_trap_tunneling_setups.m): traps near a
% contact exchange carriers with its metal; field enhancement of chosen
% capture reactions (D3RP_field_enhancement_setup.m)
trapSetups = {};
if floating
    trapSetups = D3RP_trap_tunneling_setups(model, conditions, mesh);
end
trapTunneling = ~isempty(trapSetups);
fieldEnhancement = D3RP_field_enhancement_setup(model, conditions);
% band-to-band tunneling (D3RP_band_to_band_tunneling_setup.m)
bandToBandTunneling = D3RP_band_to_band_tunneling_setup(model, conditions);
stepTrapTunneling = zeros(0, 3);
% currents: per accepted step at the outer faces; per face at the output times
stepCurrents = zeros(0, 9 + 6*Ns);
stepTunneling = zeros(0, 4);
% with conditions.schottky_barriers: the tunneling current of each barrier
% (magnitude of the carriers' flow from its metal, net and forward)
eachBarrier = tunnelingFeedback && isfield(conditions, 'schottky_barriers');
stepTunnelingEach = zeros(0, 2*numel(barriers));
rightBarriers = false;
for k = 1:numel(barriers)
    rightBarriers = rightBarriers || strcmp(barriers{k}.side, 'right');
end
for k = 1:numel(trapSetups)
    rightBarriers = rightBarriers || strcmp(trapSetups{k}.barrier.side, 'right');
end
% particles carried through the first and last face, integrated with the BDF
% formula of the steps (so that they balance the content changes exactly)
transfer_hist = zeros(2*Ns, 1);
% the particles made by the defect sources: in the interior nodes (as the
% transfers count them) and in all nodes (for the elements with fixed totals)
generated_hist = zeros(2*Ns, 1);
stepGenerated = zeros(0, Ns);
J_faces = cell(1, nout + 1);
J_faces{1} = struct('J_species', NaN(Ns, mesh.J - 1), 'J_displacement', NaN(1, mesh.J - 1), 'flux', NaN(Ns, mesh.J - 1));
GDef0 = local_growth_deficit(y, model, mesh, dmG, c0);
GRes_L = 0;
GRes_R = 0;
GRes_hist = [0; 0];
GIns = 0;
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
EFs_out = NaN(1, nout + 1);
EFs_out(1) = bcL.EFs;
if isEFFree
    % total charge of the wafer (zero for a neutral start), held exactly
    cStartCharge = max(exp(Y0(2:end, :)) - c0, 0);
    chargeTarget = sum((model.q'*cStartCharge).*mesh.V);
end
neffL = nG + dmG'*(bcL.c.*(bcL.type == 1));
neffR = nG + dmG'*(bcR.c.*(bcR.type == 1));
dd_out = zeros(2, nout + 1);
GRes_out = zeros(2, nout + 1);
GDef_out = zeros(1, nout + 1);
GDef_out(1) = GDef0;
nIns = [0 0];
nRem = [0 0];

% elements with fixed totals that no species can carry through a surface
fixIdx = zeros(1, 0);
fixTot = zeros(1, 0);
useFixer = strcmp(sv.conservation_fixer, 'On');
if useFixer
    Y00 = reshape(y(1:nv*mesh.J), nv, mesh.J);
    c00 = max(exp(Y00(2:end, :)) - c0, 0);
    for k = 1:numel(conditions.fixed_element_names)
        kel = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
        carriers_ = model.dm(:, kel) ~= 0;
        leaks = any(bcL.type(carriers_) ~= 0) || (hasRight && any(bcR.type(carriers_) ~= 0));
        total = sum((model.dm(:, kel)'*c00).*mesh.V);
        % an element absent from the wafer (a total below 1 cm^-2, i.e. 0 up
        % to round-off) needs no fixing
        isFixed = ~leaks && total >= 1;
        if isFixed
            fixIdx(end+1) = kel;
            fixTot(end+1) = total;
        end
    end
end

t = 0;
dt = sv.dt0;
nsteps = 0;
nrej = 0;
nfail = 0;
nFullNewton = 0;
consecFail = 0;
forceBDF1 = false;
nPosRetry = 0;
nFact = 0;
haveLU = false;
a0dt_LU = 1;
lastConvFast = false;
LL = [];
stats = zeros(0, 5);
tic0 = tic;
while t < t_end*(1 - 1e-12)
    J = mesh.J;
    [isU, isPhi, noErr, N] = local_index_sets(model, mesh, bcL, bcR, interface);
    nextOut = tStops(iStop);
    dt = min(dt, sv.dt_max);
    if hasBias
        dt = min(dt, drives.bias.dt_max);
        % largest voltage change per step: slope of V(t) over the step
        slope = abs(D3RP_bias_voltage(conditions, min(t + dt, nextOut)) - D3RP_bias_voltage(conditions, t, 'after'))/dt;
        if slope*dt > drives.bias.dV_max
            dt = max(drives.bias.dV_max/slope, sv.dt_min);
        end
    end
    if hasLight
        change = abs(D3RP_light_factor(conditions, min(t + dt, nextOut)) - D3RP_light_factor(conditions, t, 'after'));
        if change > drives.light.dfactor_max
            dt = max(dt*drives.light.dfactor_max/change, sv.dt_min);
        end
    end
    if hasDefectSource
        change = D3RP_defect_generation_factor_change(defectSource, t, min(t + dt, nextOut));
        if change > defectSource.dfactor_max
            dt = max(dt*defectSource.dfactor_max/change, sv.dt_min);
        end
    end
    hitOut = t + dt >= nextOut*(1 - 1e-12);
    if hitOut
        dt = nextOut - t;
    end
    nh = numel(th_hist);
    useBDF2 = (sv.bdf_order == 2) && (nh >= 2) && (consecFail < 2) && ~forceBDF1;
    if useBDF2
        dtp = th_hist(end) - th_hist(end-1);
        w = dt/dtp;
        a0 = (1 + 2*w)/(1 + w);
        a1 = -(1 + w);
        a2 = w^2/(1 + w);
        H = a1*ch_hist{end} + a2*ch_hist{end-1};
        HD = a1*Dh_hist(end) + a2*Dh_hist(end-1);
        H_interface = a1*ih_hist{end} + a2*ih_hist{end-1};
        p = 2;
    else
        a0 = 1;
        H = -ch_hist{end};
        HD = -Dh_hist(end);
        H_interface = -ih_hist{end};
        p = 1;
    end
    ts = struct('a0', a0, 'dt', dt, 'H', H, 'HD', HD);
    if hasInterface
        ts.interface = interface;
        ts.H_interface = H_interface;
    end
    tn = t + dt;
    if hitOut
        tn = nextOut;
    end
    if hasBias
        ts.bias = struct('V_over_kT', D3RP_bias_voltage(conditions, tn)/kT, 'R_over_kT', drives.bias.series_resistance/kT);
    end
    if hasLight
        ts.generation = D3RP_light_cell_generation(conditions, mesh, tn);
        ts.generation_species = generationSpecies;
    end
    if hasDefectSource
        ts.defect_source = D3RP_defect_generation_source(defectSource, mesh.x, tn);
    end
    if trapTunneling
        ts.trap_tunneling = cell(1, numel(trapSetups));
        for k = 1:numel(trapSetups)
            entry = struct();
            entry.setup = trapSetups{k};
            entry.metal_EF_eV = local_metal_fermi_level(trapSetups{k}.barrier, bcL, bcR, kT);
            ts.trap_tunneling{k} = entry;
        end
    end
    if ~isempty(fieldEnhancement)
        ts.field_enhancement = fieldEnhancement;
    end
    if ~isempty(bandToBandTunneling)
        ts.band_to_band_tunneling = bandToBandTunneling;
    end
    if tunnelingFeedback
        ts.tunneling = cell(1, numel(barriers));
        for k = 1:numel(barriers)
            entry = struct();
            entry.barrier = barriers{k};
            entry.metal_EF_eV = local_metal_fermi_level(barriers{k}, bcL, bcR, kT);
            vRLast = 0;
            if strcmp(barriers{k}.side, 'right')
                vRLast = yh_hist{end}(end);
            end
            heldFloor = [];
            if holdFloor
                heldFloor = heldFloors{k};
            end
            entry.floor_eV = local_tunneling_floor(yh_hist{end}, model, conditions, mesh, barriers{k}, entry.metal_EF_eV, vRLast, heldFloor);
            heldFloors{k} = entry.floor_eV;
            ts.tunneling{k} = entry;
        end
    end
    if nh >= 3
        yp = local_lagrange(th_hist(end-2:end), yh_hist(end-2:end), tn);
        efac = dt/(tn - th_hist(end-2));
    elseif nh == 2
        yp = local_lagrange(th_hist(end-1:end), yh_hist(end-1:end), tn);
        efac = 0.5*dt/(tn - th_hist(end-1));
    else
        yp = yh_hist{end};
        efac = 0;
    end
    yp(isU) = max(min(yp(isU), sv.u_max), wmin);

    % Newton iterations (chord/simplified Newton: the LU factorization of the
    % Jacobian is reused while the iteration contracts fast, and refreshed
    % when it does not)
    ynew = yp;
    conv = false;
    % reuse the factorization of the previous step when the time step and
    % the mesh have not changed much (the chord test below refreshes it if
    % the iteration does not contract)
    refresh = true;
    if haveLU
        sameSize = size(LL, 1) == N;
        ratioOK = abs(log((a0/dt)/a0dt_LU)) < log(sv.jac_reuse_ratio);
        refresh = ~(sameSize && ratioOK && lastConvFast);
    end
    % a chord iteration that does not converge can be caught in a cycle of
    % updates (a trace species near its noise floor) that Newton with a fresh
    % Jacobian at every iteration does not have: the step is then tried once
    % more from the predictor with full Newton before the time step is cut
    fullNewton = false;
    for attempt = 1:2
        fullNewton = attempt == 2;
        if fullNewton
            ynew = yp;
            refresh = true;
            nFullNewton = nFullNewton + 1;
        end
        dprev = Inf;
        itlog = {};
        for it = 1:sv.newton_maxit
            if refresh
                [F, Jm] = D3RP_assemble(ynew, model, conditions, mesh, bcL, bcR, ts, true);
                % the rows are equilibrated (largest entry 1) before the LU: the
                % Jacobian is badly conditioned (fast reactions next to slow
                % transport), and without it the updates of the potential are
                % inaccurate and Newton diverges for steps of ~1 ms and longer.
                % The node-major ordering is banded: no column permutation.
                row_scale = 1./full(max(abs(Jm), [], 2));
                [LL, UU, PP] = lu(spdiags(row_scale, 0, numel(row_scale), numel(row_scale))*Jm);
                nFact = nFact + 1;
                refresh = false;
                haveLU = true;
                a0dt_LU = a0/dt;
                justFactored = true;
            else
                F = D3RP_assemble(ynew, model, conditions, mesh, bcL, bcR, ts, false);
                justFactored = false;
            end
            bad = any(~isfinite(F));
            if bad
                break
            end
            % the Jacobian of log concentrations and potential is badly scaled by
            % nature (RCOND ~ 1e-19 is common); the step is checked below (finite,
            % limited, convergence test), so MATLAB's near-singular warning, which
            % otherwise floods the command window thousands of times, is silenced
            warning_state = warning('off', 'MATLAB:nearlySingularMatrix');
            dy = -(UU\(LL\(PP*(row_scale.*F))));
            warning(warning_state);
            bad = any(~isfinite(dy));
            if bad
                break
            end
            du = max(abs(dy(isU)));
            dp = max(abs(dy(isPhi)));
            [~, kmax] = max(abs(dy).*isU);
            ksp = mod(kmax - 1, nv);
            knode = floor((kmax - 1)/nv) + 1;
            [~, kpm] = max(abs(dy).*isPhi);
            pnode = floor((kpm - 1)/nv) + 1;
            itlog{it} = sprintf('      it %2d  max|du| = %9.3e (%s at node %d)  max|dphi| = %9.3e (node %d)  refresh %d', it, du, model.names{max(ksp, 1)}, knode, dp, pnode, refresh);
            isDebug = isfield(sv, 'debug') && sv.debug;
            if isDebug
                fprintf('%s\n', itlog{it});
            end
            % component-wise limiting of the update (log variables and psi/kBT);
            % clipping only blocks convergence for species that are not negligible
            cpre = max(exp(ynew(isU)) - c0, 0);
            wpre = cpre./(cpre + sv.atol_conc);
            dyU = dy(isU);
            clippedU = any((abs(dyU) > sv.du_limit) & (wpre > 1e-6));
            clipped = clippedU || (dp > sv.dphi_limit);
            % a step from a reused (chord) factorization that would have to be
            % clipped is not applied: the Jacobian is nearly singular, so the
            % factorization of a slightly different state can give a step that
            % is wrong by orders of magnitude, and applying it clipped leads to
            % limit cycles.  The Jacobian is refreshed and the step recomputed.
            reusedJacobian = ~justFactored;
            if clipped && reusedJacobian
                refresh = true;
                continue
            end
            dy(isU) = max(min(dyU, sv.du_limit), -sv.du_limit);
            dy(isPhi) = max(min(dy(isPhi), sv.dphi_limit), -sv.dphi_limit);
            yold = ynew;
            ynew = ynew + dy;
            ynew(isU) = max(min(ynew(isU), sv.u_max), wmin);
            cc = max(exp(ynew(isU)) - c0, 0);
            wU = max(cc./(cc + sv.atol_conc), wpre);
            % actual change (an update pushing a species below c = 0 is projected away)
            errU = max(abs(ynew(isU) - yold(isU)).*wU);
            dnow = max(errU, dp/sv.newton_tol_phi*sv.newton_tol);
            isConv = ~clipped && (errU < sv.newton_tol) && (dp < sv.newton_tol_phi);
            % roundoff floor: with a fresh Jacobian the update no longer decreases
            % although it is already tiny -> converged to machine precision
            freshJac = ~refresh && (it > 1) && justFactored;
            stalled = freshJac && ~clipped && (max(errU, dp) < sv.newton_floor) && (dnow > 0.5*dprev);
            if isConv || stalled
                conv = true;
                break
            end
            slowContraction = (dnow > sv.chord_rate*dprev) || clipped;
            if slowContraction
                refresh = true;
            end
            dprev = dnow;
            if fullNewton
                refresh = true;
            end
        end
        if conv
            break
        end
    end
    lastConvFast = conv && (it <= sv.jac_reuse_maxit) && ~fullNewton;
    if ~conv && (sv.verbose > 1)
        fprintf('    Newton failure at t = %10.4e, dt = %9.3e (order %d):\n', t, dt, p);
        nlog = numel(itlog);
        klo = max(1, nlog - 4);
        for kl = klo:nlog
            fprintf('%s\n', itlog{kl});
        end
    end
    if ~conv
        isDebug = isfield(sv, 'debug') && sv.debug;
        if isDebug
            save('-v7', 'D3RP_debug_failure.mat', 'y', 'yp', 'ts', 'model', 'mesh', 'bcL', 'bcR', 't', 'dt');
        end
        nfail = nfail + 1;
        consecFail = consecFail + 1;
        dt = dt/4;
        tooSmall = dt < sv.dt_min;
        if tooSmall
            error('D3RP_transient: time step below dt_min at t = %g s', t)
        end
        continue
    end

    % positivity / conservation check: BDF2 is not positivity preserving, so
    % a rapidly decaying species can be required to go negative; it is then
    % held at c = 0 and its balance is violated.  If the implied concentration
    % error exceeds atol_conc, redo the step with (positivity-preserving) BDF1.
    tsU = ts;
    tsU.noscale = true;
    [Fu, ~, auxa] = D3RP_assemble(ynew, model, conditions, mesh, bcL, bcR, tsU, false);
    if useBDF2
        Fu = reshape(Fu(1:nv*J), nv, J);
        cerr = abs(Fu(2:end, :))*dt./(a0*mesh.V);
        NE = reshape(noErr(1:nv*J), nv, J);
        cerr(NE(2:end, :)) = 0;
        Yn = reshape(ynew(1:nv*J), nv, J);
        atClamp = Yn(2:end, :) <= wmin + 1e-9;
        cerr(~atClamp) = 0;
        badPos = max(cerr(:)) > sv.atol_conc;
        if badPos
            forceBDF1 = true;
            nPosRetry = nPosRetry + 1;
            continue
        end
    end

    % currents of the step: conduction e*q_i*Flux_i at every face and
    % the displacement current d(eps*E)/dt with the BDF formula of the step
    % (with the same formula in the species balances the total is the same
    % at every face)
    if useBDF2
        J_displacement = (a0*auxa.D_faces + a1*Dfaces_hist{end} + a2*Dfaces_hist{end-1})/dt;
    else
        J_displacement = (auxa.D_faces - Dfaces_hist{end})/dt;
    end
    J_species = e*q.*auxa.Flux;
    J_total = sum(J_species, 1) + J_displacement;
    auxEntries = local_entries(auxa);
    for k = 1:numel(auxEntries)
        J_total = J_total + auxEntries{k}.face_current;
    end
    J_mean = mean(J_total);
    J_spread = max(abs(J_total - J_mean));

    % local error estimate
    if efac > 0
        ev = (ynew - yp)*efac;
        cc = max(exp(ynew(isU)) - c0, 0);
        wv = ones(N, 1);
        wv(isU) = cc./(cc + sv.atol_conc);
        wv(noErr) = 0;
        errn = max(abs(ev).*wv)/sv.rtol;
    else
        errn = 0;
    end
    % option: the terminal current controls the step too
    if currentControl
        errn = max(errn, local_current_error(th_hist, Jh_hist, Sh_hist, tn, dt, J_mean, J_spread, sv.rtol, currentAtol));
    end
    if errn > 1
        nrej = nrej + 1;
        fac = max(0.2, 0.9*errn^(-1/(p + 1)));
        dt = dt*fac;
        tooSmall = dt < sv.dt_min || t + dt <= t;
        if tooSmall
            which = 'concentrations';
            if currentControl
                which = 'concentrations and terminal current';
            end
            error('D3RP_transient: the error control (%s) needs a time step below dt_min at t = %g s', which, t)
        end
        continue
    end

    J_scale = max(auxa.gross_current + abs(J_displacement));
    vRNow = 0;
    if floating
        vRNow = ynew(end);
    end
    faceFlux = [auxa.Flux(:, 1); auxa.Flux(:, end)];
    for k = 1:numel(auxEntries)
        % the carriers from the metals (tunneled into the band or into traps)
        % that cross the first and the last face
        carrierSpecies = auxEntries{k}.barrier.species;
        faceFlux(carrierSpecies) = faceFlux(carrierSpecies) + auxEntries{k}.face_flux(1);
        faceFlux(Ns + carrierSpecies) = faceFlux(Ns + carrierSpecies) + auxEntries{k}.face_flux(end);
    end
    if useBDF2
        transferNew = (dt*faceFlux - a1*transfer_hist(:, end) - a2*transfer_hist(:, end-1))/a0;
    else
        transferNew = transfer_hist(:, end) + dt*faceFlux;
    end
    if hasDefectSource
        % the particles made in the interior nodes and in all nodes, with the
        % same formula
        made = [sum(ts.defect_source(:, 2:end-1), 2); sum(ts.defect_source, 2)];
        if useBDF2
            generatedNew = (dt*made - a1*generated_hist(:, end) - a2*generated_hist(:, end-1))/a0;
        else
            generatedNew = generated_hist(:, end) + dt*made;
        end
        stepGenerated(end+1, :) = generatedNew(1:Ns)';
    end
    V_applied = NaN;
    if hasBias
        V_applied = D3RP_bias_voltage(conditions, tn);
    end
    stepCurrents(end+1, :) = [tn, V_applied, vRNow*kT, J_mean, max(abs(J_total - J_mean))/max([J_scale, continuity_floor/dt, 1e-300]), J_displacement(1), J_displacement(end), J_species(:, 1)', J_species(:, end)', auxa.Flux(:, 1)', auxa.Flux(:, end)', transferNew', auxa.gross_current(1) + abs(J_displacement(1)), auxa.gross_current(end) + abs(J_displacement(end))];
    if tunnelingFeedback
        entries = auxa.tunneling;
        stepTunneling(end+1, :) = [local_total(entries, 'J_A_cm2', 0), local_total(entries, 'J_forward_A_cm2', 0), local_total(entries, 'face_current', 1), local_total(entries, 'face_current', -1)];
        if eachBarrier
            fromMetal = zeros(1, numel(entries));
            forwardFromMetal = zeros(1, numel(entries));
            for k = 1:numel(entries)
                fromMetal(k) = entries{k}.from_metal_A_cm2;
                forwardFromMetal(k) = entries{k}.forward_from_metal_A_cm2;
            end
            stepTunnelingEach(end+1, :) = [fromMetal, forwardFromMetal];
        end
    end
    if trapTunneling
        entries = auxa.trap_tunneling;
        stepTrapTunneling(end+1, :) = [local_total(entries, 'J_A_cm2', 0), local_total(entries, 'face_current', 1), local_total(entries, 'face_current', -1)];
    end

    % accept the step
    consecFail = 0;
    forceBDF1 = false;
    t = tn;
    nsteps = nsteps + 1;
    y = ynew;
    th_hist = [th_hist t];
    yh_hist{end+1} = y;
    ch_hist{end+1} = auxa.c;
    if hasInterface
        ih_hist{end+1} = auxa.interface_n;
    else
        ih_hist{end+1} = zeros(0, 1);
    end
    Dh_hist = [Dh_hist auxa.D1];
    Dfaces_hist{end+1} = auxa.D_faces;
    transfer_hist = [transfer_hist transferNew];
    if hasDefectSource
        generated_hist = [generated_hist generatedNew];
    end
    Jh_hist = [Jh_hist J_mean];
    Sh_hist = [Sh_hist J_spread];
    tooMany = numel(th_hist) > 3;
    if tooMany
        th_hist = th_hist(end-2:end);
        yh_hist = yh_hist(end-2:end);
        ch_hist = ch_hist(end-2:end);
        ih_hist = ih_hist(end-2:end);
        Dh_hist = Dh_hist(end-2:end);
        Dfaces_hist = Dfaces_hist(end-2:end);
        transfer_hist = transfer_hist(:, end-2:end);
        if hasDefectSource
            generated_hist = generated_hist(:, end-2:end);
        end
        Jh_hist = Jh_hist(end-2:end);
        Sh_hist = Sh_hist(end-2:end);
    end
    stats(end+1, :) = [t dt it errn p];
    if sv.verbose > 1
        fprintf('    step %5d  t = %10.4e  dt = %9.3e  order %d  Newton %2d  err %6.3f  (rej %d, fail %d, pos %d, LU %d)\n', nsteps, t, dt, p, it, errn, nrej, nfail, nPosRetry, nFact);
    end
    isDbgC = isfield(sv, 'debug_conservation') && sv.debug_conservation;
    if isDbgC
        iFx = find(strcmp(defects.element_names, conditions.fixed_element_names{1}));
        FxNow = sum((model.dm(:, iFx)'*auxa.c).*mesh.V);
        if nsteps == 1
            FxRef = FxNow;
        end
        relFx = FxNow/FxRef - 1;
        [Fc, ~] = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, ts, false);
        tsU = ts;
        tsU.noscale = true;
        Fu = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, tsU, false);
        Fu = reshape(Fu(1:nv*J), nv, J);
        Fu = Fu(2:end, :);
        Fu(:, 1) = Fu(:, 1).*(bcL.type ~= 1);
        fxErr = model.dm(:, iFx).*Fu*dt/a0;
        [~, kfx] = max(abs(fxErr(:)));
        [ifx, jfx] = ind2sub(size(fxErr), kfx);
        fprintf('      fixed-element mass error this step %10.3e cm-2 (largest: %s@%d %10.3e, c=%.3e)\n', sum(fxErr(:)), model.names{ifx}, jfx, fxErr(kfx), auxa.c(ifx, jfx));
        [fmx, kf] = max(abs(Fc));
        ksp = mod(kf - 1, nv);
        knd = floor((kf - 1)/nv) + 1;
        nmF = 'phi';
        if ksp > 0
            nmF = model.names{ksp};
        end
        fprintf('  step %4d t=%9.3e dt=%9.3e it=%d p=%d dN/N(fixed)=%10.3e  max|F|=%9.2e (%s@%d, w-wmin=%.2e)\n', nsteps, t, dt, it, p, relFx, fmx, nmF, knd, y(kf) - wmin);
    end

    % exact conservation of elements that cannot leave the wafer (e.g. dopants):
    % with very large time steps the roundoff of fast reaction terms
    % (~eps*rate*dt) can accumulate; restore the conserved total by a uniform
    % rescaling of the species that contain the element (relative changes are
    % ~1e-12 per step and only appear for anneal times >> 1e5 s)
    dopantsRescaled = false;
    if hasDefectSource
        % the fixed totals grow by what the defect sources made in the step
        madeInStep = generated_hist(Ns+1:end, end) - generated_hist(Ns+1:end, end-1);
        for kf = 1:numel(fixIdx)
            fixTot(kf) = fixTot(kf) + model.dm(:, fixIdx(kf))'*madeInStep;
        end
    end
    for kf = 1:numel(fixIdx)
        dmk = model.dm(:, fixIdx(kf));
        totNow = sum((dmk'*auxa.c).*mesh.V);
        ratio = fixTot(kf)/totNow;
        needFix = abs(ratio - 1) > 1e-13;
        if needFix
            dopantsRescaled = true;
            spk = dmk ~= 0;
            Yk = reshape(y(1:nv*J), nv, J);
            ck = max(exp(Yk(2:end, :)) - c0, 0);
            ck(spk, :) = ck(spk, :)*ratio;
            Yk(2:end, :) = log(ck + c0);
            y(1:nv*J) = Yk(:);
            auxa.c = ck;
            ch_hist{end} = ck;
            yh_hist{end} = y;
        end
    end

    % free surface Fermi level: the dopant rescaling also changes the charge
    % (the dopants are charged), which is restored from the free carriers
    if isEFFree && dopantsRescaled
        Yk = reshape(y(1:nv*J), nv, J);
        Yk = local_restore_charge(Yk, mesh.V, chargeTarget, model, c0, 'left');
        y(1:nv*J) = Yk(:);
        auxa.c = max(exp(Yk(2:end, :)) - c0, 0);
        ch_hist{end} = auxa.c;
        yh_hist{end} = y;
    end

    % free surface Fermi level: the surface values of the accepted step (for
    % new surface nodes and the growth bookkeeping)
    if isEFFree
        bcL.phi = y(1);
        bcL.EFs = bcL.E_ref + kT*bcL.phi;
        bcL.c = D3RP_surface_concentrations(model, conditions, bcL, bcL.EFs);
        neffL = nG + dmG'*(bcL.c.*(bcL.type == 1));
    end

    % growth-element atoms delivered to the surfaces (atoms/cm2), integrated
    % with the same BDF formula as the species equations so that they are
    % conserved exactly
    Gout = [-dmG'*auxa.Fin_L; 0];
    if hasRight
        Gout(2) = -dmG'*auxa.Fin_R;
    end
    if useBDF2
        GNew = (dt*Gout - a1*GRes_hist(:, end) - a2*GRes_hist(:, end-1))/a0;
    else
        GNew = GRes_hist(:, end) + dt*Gout;
    end
    GRes_hist = [GRes_hist GNew];
    nGh = size(GRes_hist, 2);
    if nGh > 3
        GRes_hist = GRes_hist(:, end-2:end);
    end
    GRes_L = GNew(1);
    GRes_R = GNew(2);

    % surface growth / recession by mesh-node insertion or removal
    meshChanged = false;
    GDefBefore = local_growth_deficit(y, model, mesh, dmG, c0);
    if growOn
        sL = -GRes_L/neffL;
        needIns = sL < mesh.x(1) - 0.5*h_ins;
        needRem = sL > mesh.x(1) + 0.5*(mesh.x(2) - mesh.x(1));
        if needIns
            [mesh, y] = local_insert(mesh, y, model, bcL, 'left', h_ins, floating, c0);
            nIns(1) = nIns(1) + 1;
            meshChanged = true;
        elseif needRem
            [mesh, y] = local_remove(mesh, y, model, bcL, 'left', floating, c0);
            nRem(1) = nRem(1) + 1;
            meshChanged = true;
        end
        if hasRight
            sR = mesh.L0 + GRes_R/neffR;
            needIns = sR > mesh.x(end) + 0.5*h_ins;
            needRem = sR < mesh.x(end) - 0.5*(mesh.x(end) - mesh.x(end-1));
            if needIns
                [mesh, y] = local_insert(mesh, y, model, bcR, 'right', h_ins, floating, c0);
                nIns(2) = nIns(2) + 1;
                meshChanged = true;
            elseif needRem
                [mesh, y] = local_remove(mesh, y, model, bcR, 'right', floating, c0);
                nRem(2) = nRem(2) + 1;
                meshChanged = true;
            end
        end
    end
    if meshChanged
        [th_hist, yh_hist, ch_hist, Dh_hist, Dfaces_hist, ih_hist] = local_reset_history(t, y, model, conditions, mesh, bcL, bcR, interface);
        Jh_hist = NaN;
        Sh_hist = NaN;
        transfer_hist = transfer_hist(:, end);
        generated_hist = generated_hist(:, end);
        GRes_hist = GRes_hist(:, end);
        GIns = GIns + local_growth_deficit(y, model, mesh, dmG, c0) - GDefBefore;
    end

    reachedStop = abs(t - nextOut) <= 1e-12*max(nextOut, 1e-30);
    atOut = reachedStop && stopIsOutput(iStop);
    if reachedStop
        iStop = iStop + 1;
    end
    if atOut
        iout = iout + 1;
        Yc{iout} = y;
        Xc{iout} = mesh.x;
        if meshChanged
            J_faces{iout} = struct('J_species', NaN(Ns, mesh.J - 1), 'J_displacement', NaN(1, mesh.J - 1), 'flux', NaN(Ns, mesh.J - 1));
        else
            J_faces{iout} = struct('J_species', J_species, 'J_displacement', J_displacement, 'flux', auxa.Flux);
            if tunnelingFeedback
                J_faces{iout}.J_tunneling = local_total(auxa.tunneling, 'face_current', 0);
            end
            if trapTunneling
                J_faces{iout}.J_trap_tunneling = local_total(auxa.trap_tunneling, 'face_current', 0);
            end
        end
        dd_out(:, iout) = [GRes_L/neffL; GRes_R/neffR];
        EFs_out(iout) = bcL.EFs;
        GRes_out(:, iout) = [GRes_L; GRes_R];
        GDef_out(iout) = local_growth_deficit(y, model, mesh, dmG, c0) - GIns;
        if sv.verbose
            fprintf('t = %10.4e s  step %5d  dt = %9.3e s  Newton %2d  rej %d  fail %d  growth %7.3f nm  %6.1f s\n', t, nsteps, dt, it, nrej, nfail, 1e7*GRes_L/neffL, toc(tic0));
        end
    end

    % next step size
    if errn > 0
        fac = min(sv.dt_growth_max, max(0.2, 0.9*errn^(-1/(p + 1))));
    else
        fac = sv.dt_growth_max;
    end
    slowNewton = it > sv.newton_slow;
    if slowNewton
        fac = min(fac, 1);
    end
    if useBDF2
        fac = min(fac, 2.0);
    end
    if meshChanged
        fac = min(fac, 1);
    end
    dt = dt*fac;
    % a step of the source voltage or the light: restart the integration
    % (BDF1, no extrapolation across the jump) with a small step
    atJump = reachedStop && any(abs(jumpTimes - t) <= 1e-12*max(t, 1e-30));
    if atJump
        [th_hist, yh_hist, ch_hist, Dh_hist, Dfaces_hist, ih_hist] = local_reset_history(t, y, model, conditions, mesh, bcL, bcR, interface);
        Jh_hist = NaN;
        Sh_hist = NaN;
        transfer_hist = transfer_hist(:, end);
        generated_hist = generated_hist(:, end);
        GRes_hist = GRes_hist(:, end);
        dt = sv.dt0;
    end
end
sol.t = tout_all;
sol.Yc = Yc;
sol.Xc = Xc;
sol.mesh_final = mesh;
columns = stepCurrents;
sol.currents.t = columns(:, 1);
sol.currents.V_applied = columns(:, 2);
sol.currents.V_device = columns(:, 3);
sol.currents.J_total = columns(:, 4);
sol.currents.continuity_error = columns(:, 5);
sol.currents.J_displacement_left = columns(:, 6);
sol.currents.J_displacement_right = columns(:, 7);
sol.currents.J_species_left = columns(:, 7 + (1:Ns));
sol.currents.J_species_right = columns(:, 7 + Ns + (1:Ns));
sol.currents.flux_left = columns(:, 7 + 2*Ns + (1:Ns));
sol.currents.flux_right = columns(:, 7 + 3*Ns + (1:Ns));
sol.currents.transferred_left = columns(:, 7 + 4*Ns + (1:Ns));
sol.currents.transferred_right = columns(:, 7 + 5*Ns + (1:Ns));
sol.currents.gross_current_left = columns(:, 8 + 6*Ns);
sol.currents.gross_current_right = columns(:, 9 + 6*Ns);
if hasDefectSource
    sol.currents.generated = stepGenerated;
end
if tunnelingFeedback
    sol.currents.J_tunneling = stepTunneling(:, 1);
    sol.currents.J_tunneling_forward = stepTunneling(:, 2);
    sol.currents.J_tunneling_left = stepTunneling(:, 3);
    if rightBarriers
        sol.currents.J_tunneling_right = stepTunneling(:, 4);
    end
    if eachBarrier
        names = cell(1, numel(barriers));
        for k = 1:numel(barriers)
            names{k} = barriers{k}.name;
        end
        sol.currents.tunneling_barriers = names;
        sol.currents.J_tunneling_from_metal = stepTunnelingEach(:, 1:numel(barriers));
        sol.currents.J_tunneling_forward_from_metal = stepTunnelingEach(:, numel(barriers) + 1:end);
    end
end
if trapTunneling
    sol.currents.J_trap_tunneling = stepTrapTunneling(:, 1);
    sol.currents.J_trap_tunneling_left = stepTrapTunneling(:, 2);
    if rightBarriers
        sol.currents.J_trap_tunneling_right = stepTrapTunneling(:, 3);
    end
end
sol.J_faces = J_faces;
sol.surface_growth_cm = dd_out;
sol.EFs_left_t = EFs_out;
sol.G_to_surface_cm2 = GRes_out;
sol.G_deficit_cm2 = GDef_out;
sol.nodes_inserted = nIns;
sol.nodes_removed = nRem;
sol.nsteps = nsteps;
sol.nrejected = nrej;
sol.nfailed = nfail;
sol.full_newton_retries = nFullNewton;
sol.n_positivity_retries = nPosRetry;
sol.n_factorizations = nFact;
sol.step_stats = stats;
sol.wall_time = toc(tic0);
sol.interface = interface;
end


function [isU, isPhi, noErr, N] = local_index_sets(model, mesh, bcL, bcR, interface)
nv = model.Ns + 1;
J = mesh.J;
isU = true(nv, J);
isU(1, :) = false;
noErr = false(nv, J);
% a free surface Fermi level (phi_1), or phi_1 behind an interfacial layer,
% is a dynamic unknown with error control
isEFFree = isfield(bcL, 'EF_free') && bcL.EF_free;
phiFree = isEFFree || (~isempty(interface) && ~isempty(interface.layer));
noErr(1, 1) = ~phiFree;
noErr(2:end, 1) = bcL.type == 1;
hasRight = ~mesh.symmetric;
if hasRight
    noErr(1, J) = true;
    noErr(2:end, J) = bcR.type == 1;
end
isU = isU(:);
noErr = noErr(:);
if ~isempty(interface)
    % interface states: shifted-log sheet densities, with error control
    isU = [isU; true(interface.n_unknowns, 1)];
    noErr = [noErr; false(interface.n_unknowns, 1)];
end
if hasRight
    isU = [isU; false];
    noErr = [noErr; false];
end
isPhi = ~isU;
N = numel(isU);
end


function [th, yh, ch, Dh, Dfaces, ih] = local_reset_history(t, y, model, conditions, mesh, bcL, bcR, interface)
ts0 = struct('a0', 1, 'dt', 1, 'H', zeros(model.Ns, mesh.J), 'HD', 0);
if ~isempty(interface)
    ts0.interface = interface;
end
[~, ~, aux] = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, ts0, false);
th = t;
yh = {y};
ch = {aux.c};
Dh = aux.D1;
Dfaces = {aux.D_faces};
ih = {zeros(0, 1)};
if ~isempty(interface)
    ih = {aux.interface_n};
end
end


function GDef = local_growth_deficit(y, model, mesh, dmG, c0)
% growth-element content of the crystal relative to the perfect host
% (cm^-2): sum V*dm*c
nv = model.Ns + 1;
Y = reshape(y(1:nv*mesh.J), nv, mesh.J);
c = max(exp(Y(2:end, :)) - c0, 0);
GDef = sum((dmG'*c).*mesh.V);
end


function mesh = local_rebuild(mesh, x)
mesh.x = x;
mesh.J = numel(x);
mesh.h = diff(x);
V = zeros(1, mesh.J);
V(1:end-1) = V(1:end-1) + mesh.h/2;
V(2:end) = V(2:end) + mesh.h/2;
mesh.V = V;
end


function [mesh, y] = local_insert(mesh, y, model, bc, side, h_ins, floating, c0)
% add a new surface node of freshly grown crystal in equilibrium with the
% ambient (Dirichlet species at their surface values, others ~0).  With a free
% surface Fermi level (bc.EF_free) the charge that the new node brings is taken
% back from the free carriers (local_restore_charge), so that the wafer stays
% neutral.
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
vR = 0;
if floating
    vR = y(end);
end
isEFFree = isfield(bc, 'EF_free') && bc.EF_free;
if isEFFree
    cBefore = max(exp(Y(2:end, :)) - c0, 0);
    chargeBefore = sum((model.q'*cBefore).*mesh.V);
end
newc = log(c0)*ones(model.Ns, 1);
isDir = bc.type == 1;
newc(isDir) = log(bc.c(isDir) + c0);
isLeft = strcmp(side, 'left');
if isLeft
    col = [bc.phi; newc];
    Y = [col, Y];
    x = [mesh.x(1) - h_ins, mesh.x];
else
    col = [bc.phi - vR; newc];
    Y = [Y, col];
    x = [mesh.x, mesh.x(end) + h_ins];
end
mesh = local_rebuild(mesh, x);
if isEFFree
    Y = local_restore_charge(Y, mesh.V, chargeBefore, model, c0, side);
end
y = Y(:);
if floating
    y = [y; vR];
end
end


function Y = local_restore_charge(Y, volume, chargeTarget, model, c0, side)
% free surface Fermi level: restore the wafer's total charge after a mesh
% change or a rescaling of the dopants by a uniform relative change of the
% free electrons (or holes, if there are more of them) at every node but the
% surface node, so that the wafer stays neutral and no field appears at the
% surface (the analogue of the conservation fixer of the dopants)
c = max(exp(Y(2:end, :)) - c0, 0);
excess = sum((model.q'*c).*volume) - chargeTarget;
inside = true(1, size(c, 2));
isLeft = strcmp(side, 'left');
if isLeft
    inside(1) = false;
else
    inside(end) = false;
end
isBandCarrier = false(model.Ns, 1);
for i = 1:model.Ns
    isCarrier = model.carrier(i) > 0;
    if isCarrier
        isBandCarrier(i) = model.car_is_band(model.carrier(i));
    end
end
band = find(isBandCarrier);
amounts = zeros(numel(band), 1);
for k = 1:numel(band)
    amounts(k) = sum(c(band(k), inside).*volume(inside));
end
[largest, kLargest] = max(amounts);
i = band(kLargest);
factor = 1 - excess/(model.q(i)*max(largest, 1e-300));
factor = min(max(factor, 0.5), 2);
c(i, inside) = c(i, inside)*factor;
Y(1 + i, inside) = log(c(i, inside) + c0);
end


function [mesh, y] = local_remove(mesh, y, model, bc, side, floating, c0)
% the surface receded past the first node: drop it, keep the content of
% species that cannot leave (e.g. dopants) in the new surface node
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
vR = 0;
if floating
    vR = y(end);
end
c = max(exp(Y(2:end, :)) - c0, 0);
isLeft = strcmp(side, 'left');
if isLeft
    jg = 1;
    jk = 2;
    x = mesh.x(2:end);
else
    jg = J;
    jk = J - 1;
    x = mesh.x(1:end-1);
end
Vold = mesh.V;
mesh2 = local_rebuild(mesh, x);
if isLeft
    Vk_new = mesh2.V(1);
else
    Vk_new = mesh2.V(end);
end
keepSp = bc.type == 0;
% a free surface Fermi level: every species is merged, which conserves the
% charge; the next step brings the surface node to the surface values
isEFFree = isfield(bc, 'EF_free') && bc.EF_free;
if isEFFree
    keepSp = true(model.Ns, 1);
end
c(keepSp, jk) = (c(keepSp, jk)*Vold(jk) + c(keepSp, jg)*Vold(jg))/Vk_new;
isDir = (bc.type == 1) & ~keepSp;
c(isDir, jk) = bc.c(isDir);
Y(2:end, :) = log(c + c0);
if isLeft
    Y(1, jk) = bc.phi;
    Y = Y(:, 2:end);
else
    Y(1, jk) = bc.phi - vR;
    Y = Y(:, 1:end-1);
end
mesh = mesh2;
y = Y(:);
if floating
    y = [y; vR];
end
end


function floorEnergy = local_tunneling_floor(y, model, conditions, mesh, barrier, metalEF, vR, heldFloor)
% energy floor of the tunneling source of one barrier (D3RP_barrier_make.m)
% for one time step, from the accepted state y at its start (the floor_eV of
% its ts.tunneling entry); vR: the right contact's offset in y (right
% barriers); heldFloor (conditions.solver.tunneling_floor_hold, [] for none):
% the floor of the step before, kept while it is still good
% (D3RP_schottky_tunneling_floor_hold.m)
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
phi = Y(1, :);
c = max(exp(Y(2:end, :)) - conditions.solver.c_shift, 0);
lnc = log(max(c, 1e-300));
icar = model.icar;
deltaCarriers = carrier_degeneracy(lnc(icar, :) - D3RP_node_lnN(model, icar), model.car_is_band, model.car_degen, conditions);
kT = conditions.kB*conditions.T_anneal;
% the degeneracy term of every species (zero but for the carriers)
del = zeros(size(lnc));
del(icar, :) = deltaCarriers;
[band, quasiFermi] = D3RP_barrier_frame_energies(barrier, model, phi, metalEF, kT, vR, lnc, del);
positions = D3RP_barrier_frame_positions_nm(barrier, mesh.x);
source = D3RP_schottky_tunneling_source(positions, band, quasiFermi, conditions.T_anneal, conditions, [], false, barrier.constants);
floorEnergy = D3RP_schottky_tunneling_floor_hold(positions, band, conditions.T_anneal, conditions, heldFloor, source.floor_eV, barrier.constants);
end


function metalEF = local_metal_fermi_level(barrier, bcL, bcR, kT)
% Fermi level of the metal of a barrier's contact (eV, the bands' scale; the
% right contact's moves with the device voltage vR, added by the frame)
if strcmp(barrier.side, 'left')
    metalEF = D3RP_barrier_contact_metal_fermi_level(barrier, bcL, kT);
else
    metalEF = D3RP_barrier_contact_metal_fermi_level(barrier, bcR, kT);
end
end


function entries = local_entries(aux)
% the tunneling and trap-tunneling entries of an assembly's aux (a cell row)
entries = {};
if isfield(aux, 'tunneling')
    entries = [entries, aux.tunneling];
end
if isfield(aux, 'trap_tunneling')
    entries = [entries, aux.trap_tunneling];
end
end


function total = local_total(entries, field, index)
% sum over the barriers' entries of a field (index 0: the whole value, 1:
% its first element, -1: its last), starting from the first entry so that a
% single barrier gives its value unchanged
total = local_pick(entries{1}.(field), index);
for k = 2:numel(entries)
    total = total + local_pick(entries{k}.(field), index);
end
end


function value = local_pick(value, index)
if index == 1
    value = value(1);
elseif index == -1
    value = value(end);
end
end


function yp = local_lagrange(tt, yy, tn)
n = numel(tt);
yp = zeros(size(yy{1}));
for a = 1:n
    La = 1;
    for b = 1:n
        if b ~= a
            La = La*(tn - tt(b))/(tt(a) - tt(b));
        end
    end
    yp = yp + La*yy{a};
end
end


function err = local_current_error(th_hist, Jh_hist, Sh_hist, tn, dt, J_new, spread_new, rtol, atol)
% Local error of the terminal current (option current_step_control): the
% step's current against its extrapolation from the accepted steps since the
% last history restart (at most three, the same rule as the unknowns), scaled
% by rtol*(|J| + current_atol_A_cm2).  The part of the difference within the
% currents' own uncertainty, the spread of the total current between the
% faces of this step plus those of the steps extrapolated (Sh_hist) times the
% size of their Lagrange weights, is not counted: a current that the Newton
% tolerance leaves unresolved (e.g. near zero against large drift and
% diffusion currents) cannot be controlled by the step.  Zero while fewer
% than two currents are known.
n = numel(th_hist);
first = max(1, n - 2);
times = th_hist(first:n);
currents = Jh_hist(first:n);
spreads = Sh_hist(first:n);
known = isfinite(currents);
times = times(known);
currents = currents(known);
spreads = spreads(known);
nKnown = numel(times);
if nKnown < 2
    err = 0;
    return
end
J_predicted = local_lagrange(times, num2cell(currents), tn);
if nKnown == 3
    errorFactor = dt/(tn - times(1));
else
    errorFactor = 0.5*dt/(tn - times(1));
end
% the noise of the extrapolation: each history current enters with its
% Lagrange weight at tn
uncertainty = spread_new;
for i = 1:nKnown
    weight = 1;
    for j = 1:nKnown
        if j ~= i
            weight = weight*(tn - times(j))/(times(i) - times(j));
        end
    end
    uncertainty = uncertainty + abs(weight)*spreads(i);
end
deviation = max(abs(J_new - J_predicted) - uncertainty, 0);
err = deviation*errorFactor/(rtol*(abs(J_new) + atol));
end
