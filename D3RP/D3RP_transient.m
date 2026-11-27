function sol = D3RP_transient(model, conditions, defects, mesh, bcL, bcR, Y0)
% Isothermal time integration of the coupled D3RP-Poisson system.
%  - variable-step BDF2 (BDF1 for the first step, after a mesh change, or
%    after repeated Newton failures)
%  - damped Newton iterations on (psi/kBT, ln c) with a sparse direct solver
%  - local error control on ln(c) (weighted by c/(c+atol)) and psi/kBT using
%    the predictor-corrector difference
%  - output stored exactly at conditions.t_out
%  - Ga conservation / surface growth: the net Ga flux into each surface
%    (from the discrete balance at the surface node) is accumulated; that Ga
%    forms new Ga2O3 with O from the ambient, so the surface advances by
%    dN_Ga/n_Ga.  With conditions.surface_growth_flag = 'On' new surface nodes
%    (Sn-free, in equilibrium with the ambient) are added to the mesh as the
%    surface advances, or surface nodes removed if it recedes (their Sn and
%    other non-exchanging species are kept in the crystal).
sv = conditions.solver;
Ns = model.Ns;
nv = Ns + 1;
floating = ~mesh.symmetric;
hasRight = ~mesh.symmetric;
iGa = find(strcmp(defects.element_names, 'Ga'));
dmGa = model.dm(:, iGa);
if isempty(iGa)
    dmGa = zeros(Ns, 1);       % no Ga in the material: the Ga bookkeeping is empty
end
nGa = conditions.num_sites(1) + conditions.num_sites(2);
growOn = strcmp(conditions.surface_growth_flag, 'On');
h_ins = conditions.mesh_h0_nm*1e-7;

% convert ln(c) to the shifted-log variables w = ln(c + c0)
c0 = conditions.solver.c_shift;
wmin = log(c0);
Y0(2:end, :) = log(exp(Y0(2:end, :)) + c0);
y = Y0(:);
if floating
    y = [y; 0];
end

t_out = sort(conditions.t_out(:)');
t_end = t_out(end);
nout = numel(t_out);
Yc = cell(1, nout + 1);
Xc = cell(1, nout + 1);
Yc{1} = y;
Xc{1} = mesh.x;
tout_all = [0 t_out];
iout = 1;

[th_hist, yh_hist, ch_hist, Dh_hist] = local_reset_history(0, y, model, conditions, mesh, bcL, bcR);
GaDef0 = local_ga_deficit(y, model, mesh, dmGa, c0);
GaRes_L = 0;
GaRes_R = 0;
GaRes_hist = [0; 0];
GaIns = 0;
neffL = nGa + dmGa'*(bcL.c.*(bcL.type == 1));
neffR = nGa + dmGa'*(bcR.c.*(bcR.type == 1));
dd_out = zeros(2, nout + 1);
GaRes_out = zeros(2, nout + 1);
GaDef_out = zeros(1, nout + 1);
GaDef_out(1) = GaDef0;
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
        if ~leaks
            fixIdx(end+1) = kel;
            fixTot(end+1) = sum((model.dm(:, kel)'*c00).*mesh.V);
        end
    end
end

t = 0;
dt = sv.dt0;
nsteps = 0;
nrej = 0;
nfail = 0;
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
    [isU, isPhi, noErr, N] = local_index_sets(model, mesh, bcL, bcR);
    nextOut = t_out(iout);
    dt = min(dt, sv.dt_max);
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
        p = 2;
    else
        a0 = 1;
        H = -ch_hist{end};
        HD = -Dh_hist(end);
        p = 1;
    end
    ts = struct('a0', a0, 'dt', dt, 'H', H, 'HD', HD);
    tn = t + dt;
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
    dprev = Inf;
    itlog = {};
    for it = 1:sv.newton_maxit
        if refresh
            [F, Jm] = D3RP_assemble(ynew, model, conditions, mesh, bcL, bcR, ts, true);
            [LL, UU, PP] = lu(Jm);    % node-major ordering is banded: no column permutation (least fill)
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
        dy = -(UU\(LL\(PP*F)));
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
        dy(isU) = max(min(dyU, sv.du_limit), -sv.du_limit);
        dy(isPhi) = max(min(dy(isPhi), sv.dphi_limit), -sv.dphi_limit);
        clipped = clippedU || (dp > sv.dphi_limit);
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
    end
    lastConvFast = conv && (it <= sv.jac_reuse_maxit);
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
    if errn > 1
        nrej = nrej + 1;
        fac = max(0.2, 0.9*errn^(-1/(p + 1)));
        dt = dt*fac;
        continue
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
    Dh_hist = [Dh_hist auxa.D1];
    tooMany = numel(th_hist) > 3;
    if tooMany
        th_hist = th_hist(end-2:end);
        yh_hist = yh_hist(end-2:end);
        ch_hist = ch_hist(end-2:end);
        Dh_hist = Dh_hist(end-2:end);
    end
    stats(end+1, :) = [t dt it errn p];
    if sv.verbose > 1
        fprintf('    step %5d  t = %10.4e  dt = %9.3e  order %d  Newton %2d  err %6.3f  (rej %d, fail %d, pos %d, LU %d)\n', nsteps, t, dt, p, it, errn, nrej, nfail, nPosRetry, nFact);
    end
    isDbgC = isfield(sv, 'debug_conservation') && sv.debug_conservation;
    if isDbgC
        iSn = find(strcmp(defects.element_names, 'Sn'));
        SnNow = sum((model.dm(:, iSn)'*auxa.c).*mesh.V);
        if nsteps == 1
            SnRef = SnNow;
        end
        relSn = SnNow/SnRef - 1;
        [Fc, ~] = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, ts, false);
        tsU = ts;
        tsU.noscale = true;
        Fu = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, tsU, false);
        Fu = reshape(Fu(1:nv*J), nv, J);
        Fu = Fu(2:end, :);
        Fu(:, 1) = Fu(:, 1).*(bcL.type ~= 1);
        snErr = model.dm(:, iSn).*Fu*dt/a0;
        [~, ksn] = max(abs(snErr(:)));
        [isn, jsn] = ind2sub(size(snErr), ksn);
        fprintf('      Sn mass error this step %10.3e cm-2 (largest: %s@%d %10.3e, c=%.3e)\n', sum(snErr(:)), model.names{isn}, jsn, snErr(ksn), auxa.c(isn, jsn));
        [fmx, kf] = max(abs(Fc));
        ksp = mod(kf - 1, nv);
        knd = floor((kf - 1)/nv) + 1;
        nmF = 'phi';
        if ksp > 0
            nmF = model.names{ksp};
        end
        fprintf('  step %4d t=%9.3e dt=%9.3e it=%d p=%d dSn/Sn=%10.3e  max|F|=%9.2e (%s@%d, w-wmin=%.2e)\n', nsteps, t, dt, it, p, relSn, fmx, nmF, knd, y(kf) - wmin);
    end

    % exact conservation of elements that cannot leave the wafer (e.g. Sn):
    % with very large time steps the roundoff of fast reaction terms
    % (~eps*rate*dt) can accumulate; restore the conserved total by a uniform
    % rescaling of the species that contain the element (relative changes are
    % ~1e-12 per step and only appear for anneal times >> 1e5 s)
    for kf = 1:numel(fixIdx)
        dmk = model.dm(:, fixIdx(kf));
        totNow = sum((dmk'*auxa.c).*mesh.V);
        ratio = fixTot(kf)/totNow;
        needFix = abs(ratio - 1) > 1e-13;
        if needFix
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

    % Ga delivered to the surfaces (atoms/cm2), integrated with the same BDF
    % formula as the species equations so that Ga is conserved exactly
    Gout = [-dmGa'*auxa.Fin_L; 0];
    if hasRight
        Gout(2) = -dmGa'*auxa.Fin_R;
    end
    if useBDF2
        GaNew = (dt*Gout - a1*GaRes_hist(:, end) - a2*GaRes_hist(:, end-1))/a0;
    else
        GaNew = GaRes_hist(:, end) + dt*Gout;
    end
    GaRes_hist = [GaRes_hist GaNew];
    nGh = size(GaRes_hist, 2);
    if nGh > 3
        GaRes_hist = GaRes_hist(:, end-2:end);
    end
    GaRes_L = GaNew(1);
    GaRes_R = GaNew(2);

    % surface growth / recession by mesh-node insertion or removal
    meshChanged = false;
    GaDefBefore = local_ga_deficit(y, model, mesh, dmGa, c0);
    if growOn
        sL = -GaRes_L/neffL;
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
            sR = mesh.L0 + GaRes_R/neffR;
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
        [th_hist, yh_hist, ch_hist, Dh_hist] = local_reset_history(t, y, model, conditions, mesh, bcL, bcR);
        GaRes_hist = GaRes_hist(:, end);
        GaIns = GaIns + local_ga_deficit(y, model, mesh, dmGa, c0) - GaDefBefore;
    end

    atOut = abs(t - nextOut) <= 1e-12*max(nextOut, 1e-30);
    if atOut
        iout = iout + 1;
        Yc{iout} = y;
        Xc{iout} = mesh.x;
        dd_out(:, iout) = [GaRes_L/neffL; GaRes_R/neffR];
        GaRes_out(:, iout) = [GaRes_L; GaRes_R];
        GaDef_out(iout) = local_ga_deficit(y, model, mesh, dmGa, c0) - GaIns;
        if sv.verbose
            fprintf('t = %10.4e s  step %5d  dt = %9.3e s  Newton %2d  rej %d  fail %d  growth %7.3f nm  %6.1f s\n', t, nsteps, dt, it, nrej, nfail, 1e7*GaRes_L/neffL, toc(tic0));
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
end
sol.t = tout_all;
sol.Yc = Yc;
sol.Xc = Xc;
sol.mesh_final = mesh;
sol.surface_growth_cm = dd_out;
sol.Ga_to_surface_cm2 = GaRes_out;
sol.Ga_deficit_cm2 = GaDef_out;
sol.nodes_inserted = nIns;
sol.nodes_removed = nRem;
sol.nsteps = nsteps;
sol.nrejected = nrej;
sol.nfailed = nfail;
sol.n_positivity_retries = nPosRetry;
sol.n_factorizations = nFact;
sol.step_stats = stats;
sol.wall_time = toc(tic0);
end


function [isU, isPhi, noErr, N] = local_index_sets(model, mesh, bcL, bcR)
nv = model.Ns + 1;
J = mesh.J;
isU = true(nv, J);
isU(1, :) = false;
noErr = false(nv, J);
noErr(1, 1) = true;
noErr(2:end, 1) = bcL.type == 1;
hasRight = ~mesh.symmetric;
if hasRight
    noErr(1, J) = true;
    noErr(2:end, J) = bcR.type == 1;
end
isU = isU(:);
noErr = noErr(:);
if hasRight
    isU = [isU; false];
    noErr = [noErr; false];
end
isPhi = ~isU;
N = numel(isU);
end


function [th, yh, ch, Dh] = local_reset_history(t, y, model, conditions, mesh, bcL, bcR)
ts0 = struct('a0', 1, 'dt', 1, 'H', zeros(model.Ns, mesh.J), 'HD', 0);
[~, ~, aux] = D3RP_assemble(y, model, conditions, mesh, bcL, bcR, ts0, false);
th = t;
yh = {y};
ch = {aux.c};
Dh = aux.D1;
end


function GaDef = local_ga_deficit(y, model, mesh, dmGa, c0)
% Ga content of the crystal relative to perfect Ga2O3 (cm^-2): sum V*dm_Ga*c
nv = model.Ns + 1;
Y = reshape(y(1:nv*mesh.J), nv, mesh.J);
c = max(exp(Y(2:end, :)) - c0, 0);
GaDef = sum((dmGa'*c).*mesh.V);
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
% add a new surface node of freshly grown, Sn-free Ga2O3 in equilibrium with
% the ambient (Dirichlet species at their surface values, others ~0)
nv = model.Ns + 1;
J = mesh.J;
Y = reshape(y(1:nv*J), nv, J);
vR = 0;
if floating
    vR = y(end);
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
y = Y(:);
if floating
    y = [y; vR];
end
end


function [mesh, y] = local_remove(mesh, y, model, bc, side, floating, c0)
% the surface receded past the first node: drop it, keep the content of
% species that cannot leave (e.g. Sn) in the new surface node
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
c(keepSp, jk) = (c(keepSp, jk)*Vold(jk) + c(keepSp, jg)*Vold(jg))/Vk_new;
isDir = bc.type == 1;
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
