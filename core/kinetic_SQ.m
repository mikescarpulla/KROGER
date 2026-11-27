function sol = kinetic_SQ(conditions, defects, rxns, precips)
% Kinetic sequential quenching (0D): integrates the concentrations of all
% carriers, defect chargestates and (optionally) precipitate size
% distributions through a temperature history T(t), using only local
% reactions:
%   - the reaction network of the rxns database (capture/emission, complex
%     formation, Frenkel pairs, ...; kinetic_network),
%   - diffusion to fixed sinks (free surfaces, dislocations) as reactions
%     with the ambient reservoir:  X^q -> (atoms of X at mu_ambient) + |q| carriers
%     rate = D_X*k2*c_X, reverse by detailed balance, so the sinks also emit
%     and the crystal follows the ambient while D*k2*t >> 1 and freezes
%     defect by defect as it falls below 1 (the SQ criterion integrated in time),
%   - nucleation, growth and dissolution of precipitates (precips, precips_new).
% Charge is conserved by every reaction, so the Fermi level follows from the
% carriers without a separate neutrality condition.  Background doping is
% not included: dopants are explicit defects.
%
% Inputs (conditions):
%   kSQ_time, kSQ_T        temperature history, piecewise linear (s, K)
%   kSQ_mu_T, kSQ_mu       ambient element chemical potentials vs T
%                          (numel(kSQ_mu_T) x num_elements, eV); -Inf for
%                          absent elements, NaN for elements that cannot
%                          leave or enter (their totals are fixed by
%                          fixed_element_names / fixed_element_concs)
%   kSQ_slab_thickness     L (cm) of a slab with both faces as sinks:
%                          k2 = pi^2/L^2 (empty or Inf: no surface sink)
%   kSQ_k2_extra           other fixed sink strength (cm^-2), default 0
%   kSQ_init               'equilibrium' (default, at T(1) and the ambient)
%                          or 'user' (kSQ_init_c, Ns x 1)
%   kSQ_init_precips           optional initial precipitate cell populations
%                          (nz x 1, e.g. seeds; default: the embryo
%                          distribution in equilibrium with the monomers)
%   kSQ_t_out              output times (s), default 300 points
%   kSQ_dT_max (2 K), kSQ_dlnc_max (1), kSQ_c_floor (1e-10 cm^-3; species
%   below it do not limit the step), kSQ_precips_rel_floor (1e-14; the same for
%   precipitate variables, relative to the units in monomers + precipitates),
%   kSQ_newton_tol (1e-10), kSQ_dt0 (1e-12 s), kSQ_verbose (print every
%   n steps, 0 = quiet), kSQ_equilibrium_flag
%   ('On': also the equilibrium state at every output T, for comparison)
% precips: precipitate definitions (struct array of precips_new), or [] for none.
% Output sol: t, T, EF, c (species x times), Cfam (defect families),
%   element_totals_defects, c_equilibrium/EF_equilibrium (kSQ_equilibrium_flag)
%   and, with precipitates, z (cell number densities, cm^-3), precips_number,
%   precips_units, precips_mean_size, precips_mean_radius_nm (types x times)
%   and precips_size_grid (cell sizes and radii, precips_size_grid) for
%   size distributions (precips_size_distribution(sol.precips_size_grid, sol.z(:, k), p)).
if nargin < 4
    precips = [];
end
opt = local_options(conditions);
t0 = conditions.kSQ_time(1);
t_end = conditions.kSQ_time(end);
T0 = local_T(conditions, t0);
model = kinetic_network(defects, conditions, T0, rxns);
Ns = model.Ns;
K = model.ncar;
icar = model.icar;
hasP = ~isempty(precips);
if hasP
    precips_cells = precips_setup(precips, model, defects);
    nz = sum([precips_cells.nz]);
else
    precips_cells = struct([]);
    nz = 0;
end

%% closed (fixed-total) elements and the sink reactions
mu0 = local_mu(conditions, T0);
closed = isnan(mu0);
sk = local_sinks(model, closed);
k2_other = opt.k2_other;

%% initial state
[fixed_el, fixed_tot] = local_fixed(conditions, defects);
if strcmp(opt.init, 'user')
    c = conditions.kSQ_init_c(:);
else
    eq = kinetic_equilibrium(model, conditions, T0, mu0, fixed_el, fixed_tot);
    c = eq.c;
end
c = max(c, 1e-300);
z = zeros(nz, 1);
if hasP
    z = precips_initial(precips_cells, precips, model, conditions, T0, c);
    if isfield(conditions, 'kSQ_init_precips') && ~isempty(conditions.kSQ_init_precips)
        z = max(z, conditions.kSQ_init_precips(:));
    end
end
y = [c; z];
w = log(y);
% relevance of each variable for step control and convergence: species
% above c_floor; precipitate variables whose units exceed precips_rel_floor
% times the units held by monomers and precipitates
rel_w = ones(Ns + nz, 1);
is_z = false(Ns + nz, 1);
mono_all = [];
for p = 1:numel(precips_cells)
    rel_w(Ns + precips_cells(p).off + (1:precips_cells(p).nz)') = precips_cells(p).units;
    is_z(Ns + precips_cells(p).off + (1:precips_cells(p).nz)') = true;
    mono_all = [mono_all; precips_cells(p).mono];
end
mono_all = unique(mono_all);

%% output storage
t_out = opt.t_out(:)';
nout = numel(t_out);
C_out = zeros(Ns, nout);
Z_out = zeros(nz, nout);
T_out = zeros(1, nout);
EF_out = zeros(1, nout);
k_out = zeros(1, nout);
io = 1;
precips_data = [];
if hasP
    precips_data = precips_at_T(precips_cells, precips, model, conditions, T0);
end
while io <= nout && t_out(io) <= t0
    [C_out(:, io), Z_out(:, io), T_out(io), EF_out(io), k_out(io)] = local_record(y, Ns, model, conditions, T0, precips_cells, k2_other, hasP, precips_data);
    io = io + 1;
end

%% time stepping (backward Euler in log variables, adaptive)
t = t0;
dt = opt.dt0;
nsteps = 0;
nrej = 0;
Tm = T0;
while t < t_end*(1 - 1e-14)
    % step size limits: temperature change and output times
    dTdt = abs(local_T(conditions, min(t + 1e-9*max(1, t), t_end)) - local_T(conditions, t))/(1e-9*max(1, t));
    if dTdt > 0
        dt = min(dt, opt.dT_max/dTdt);
    end
    dt = min(dt, t_end - t);
    if io <= nout && t + dt > t_out(io)
        dt = t_out(io) - t;
    end
    t_new = t + dt;
    T_new = local_T(conditions, t_new);
    if abs(T_new - Tm) > 0
        model = kinetic_network_at_T(model, defects, conditions, T_new);
        Tm = T_new;
        if hasP
            precips_data = precips_at_T(precips_cells, precips, model, conditions, Tm);
        end
    end
    mu = local_mu(conditions, T_new);
    skT = local_sinks_at_T(sk, model, conditions, T_new, mu, k2_other);
    kbb = 0;
    if hasP
        kbb = precips_sink_strength(precips_cells, precips_data, exp(w(Ns+1:end)), k2_other);
    end
    y_old = exp(w);
    floor_v = opt.c_floor*ones(Ns + nz, 1);
    if hasP
        U_ref = sum(y_old(mono_all)) + sum(rel_w(is_z).*y_old(is_z));
        floor_v(is_z) = opt.precips_rel_floor*U_ref./rel_w(is_z);
    end
    [w_new, ok, nit] = local_newton(w, y_old, dt, model, conditions, skT, precips_cells, precips_data, kbb, opt, Ns, K, icar, floor_v);
    if ok
        dw = abs(w_new - w);
        relevant = exp(max(w_new, w)) > floor_v;
        big = max([dw(relevant); 0]);
        if big > opt.dlnc_max
            ok = false;
        end
    end
    if ~ok
        nrej = nrej + 1;
        dt = dt/4;
        if dt < 1e-30
            error('kinetic_SQ: time step underflow at t = %g s, T = %g K', t, T_new)
        end
        continue
    end
    w_prev = w;
    w = w_new;
    t = t_new;
    nsteps = nsteps + 1;
    if opt.verbose > 0 && mod(nsteps, opt.verbose) == 0
        dwv = abs(w_new - w_prev);
        dwv(~(exp(max(w_new, w_prev)) > floor_v)) = 0;
        [~, iw] = max(dwv);
        fprintf('kinetic_SQ: step %d  t = %.4e s  T = %.1f K  dt = %.3e s  rejected %d  Newton its %d  max dln %.2e at %d (%.3e)\n', nsteps, t, T_new, dt, nrej, nit, dwv(iw), iw, exp(w_new(iw)));
    end
    y = exp(w);
    while io <= nout && t_out(io) <= t*(1 + 1e-12)
        [C_out(:, io), Z_out(:, io), T_out(io), EF_out(io), k_out(io)] = local_record(y, Ns, model, conditions, T_new, precips_cells, k2_other, hasP, precips_data);
        io = io + 1;
    end
    grow = min(2, 0.7*opt.dlnc_max/max(big, 1e-6));
    if nit > 12
        grow = min(grow, 1);
    end
    dt = dt*max(grow, 0.5);
end

%% results
sol = struct();
sol.t = t_out;
sol.T = T_out;
sol.names = model.names;
sol.c = C_out;
sol.EF = EF_out;
sol.k_sink = k_out;
sol.fam_names = model.fam_names;
sol.fam_members = model.fam_members;        % rows of c in each family
Cfam = zeros(numel(model.fam_names), nout);
for f = 1:numel(model.fam_names)
    Cfam(f, :) = sum(C_out(model.fam_members{f}, :), 1);
end
sol.Cfam = Cfam;
sol.element_names = defects.element_names;
el_def = model.dm'*C_out;
sol.element_totals_defects = el_def;
sol.nsteps = nsteps;
sol.nrejected = nrej;
if hasP
    sol.precips_names = {precips_cells.name};
    sol.z_names = vertcat(precips_cells.var_names);
    sol.z = Z_out;
    el_precips = zeros(defects.num_elements, nout);
    sol.precips_number = zeros(numel(precips_cells), nout);
    sol.precips_units = zeros(numel(precips_cells), nout);
    for p = 1:numel(precips_cells)
        iz = precips_cells(p).off + (1:precips_cells(p).nz)';
        units = precips_cells(p).units'*Z_out(iz, :);
        nums = sum(Z_out(iz, :), 1);
        sol.precips_number(p, :) = nums;
        sol.precips_units(p, :) = units;
        sol.precips_mean_size(p, :) = units./max(nums, 1e-300);
        sol.precips_mean_radius_nm(p, :) = 1e7*(3*precips(p).Omega*sol.precips_mean_size(p, :)/(4*pi)).^(1/3);
        el_precips = el_precips + precips_cells(p).u'*units;
    end
    sol.element_totals_precips = el_precips;
    % size cells of every type, for size distributions (precips_size_distribution)
    unit_radius_cm = zeros(1, numel(precips_cells));
    for p = 1:numel(precips_cells)
        unit_radius_cm(p) = (3*precips(p).Omega/(4*pi))^(1/3);
    end
    sol.precips_size_grid = precips_size_grid(precips_cells, unit_radius_cm);
end
if strcmp(opt.eqflag, 'On')
    sol.c_equilibrium = zeros(Ns, nout);
    sol.EF_equilibrium = zeros(1, nout);
    for k = 1:nout
        mk = kinetic_network_at_T(model, defects, conditions, T_out(k));
        eqk = kinetic_equilibrium(mk, conditions, T_out(k), local_mu(conditions, T_out(k)), fixed_el, fixed_tot);
        sol.c_equilibrium(:, k) = eqk.c;
        sol.EF_equilibrium(k) = eqk.EF;
    end
end
end


function [w, ok, it] = local_newton(w, y_old, dt, model, conditions, skT, precips_cells, precips_data, kbb, opt, Ns, K, icar, floor_v)
% backward Euler step: y(w) - y_old - dt*F(y(w)) = 0, Newton in w = ln y,
% residual scaled by the turnover of each variable, backtracking line search
% on the scaled residual of the relevant variables
ok = false;
n = numel(w);
[F, Jw, gross] = local_rhs(w, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, true);
[r, sc, merit] = local_res(w, y_old, dt, F, gross, floor_v);
for it = 1:opt.maxit
    y = exp(w);
    Jw = local_negligible_block(Jw, y, y_old, floor_v, Ns);
    A = spdiags(y, 0, n, n) - dt*Jw;
    A = spdiags(sc, 0, n, n)*A;
    % column equilibration: columns of negligible variables are ~y tiny
    cs = full(max(abs(A), [], 1))';
    cs(~(cs > 0)) = 1;
    dw = -((A*spdiags(1./cs, 0, n, n))\r)./cs;
    % large steps are allowed only for negligible variables
    lim = 5*ones(n, 1);
    lim(y < floor_v & y_old < floor_v) = 50;
    dw = max(min(dw, lim), -lim);
    if any(~isfinite(dw))
        return
    end
    lam = 1;
    for ib = 1:8
        w_try = max(w + lam*dw, -650);
        [F, Jw_try, gross] = local_rhs(w_try, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, true);
        [r_try, sc_try, merit_try] = local_res(w_try, y_old, dt, F, gross, floor_v);
        if merit_try < merit || merit_try < opt.tol^2
            break
        end
        lam = lam/2;
    end
    w = w_try;
    Jw = Jw_try;
    r = r_try;
    sc = sc_try;
    merit = merit_try;
    relevant = exp(w) > floor_v | y_old > floor_v;
    % convergence on the variables that matter; negligible ones (below
    % their floor before and after) may sit at the floor
    if max([abs(r(relevant)); 0]) < opt.tol && max([abs(lam*dw(relevant)); 0]) < 1e-6
        ok = true;
        return
    end
    if opt.debug
        rr = abs(r);
        rr(~relevant) = 0;
        [~, iw] = max(rr);
        fprintf('  newton it %d: max|r| %.2e at %d (y %.2e), lambda %.3g\n', it, rr(iw), iw, exp(w(iw)), lam);
    end
end
relevant = exp(w) > floor_v | y_old > floor_v;
ok = max([abs(r(relevant)); 0]) < 100*opt.tol;
end


function Jw = local_negligible_block(Jw, y, y_old, floor_v, Ns)
% couplings among negligible precipitate cells (below their floor before
% and after) are dropped from the Newton matrix (their diagonal and their
% couplings to the relevant variables are kept).  A chain of empty cells
% just ahead of the growth front otherwise makes the matrix singular to
% machine precision (pure exchange between cells whose populations are far
% below the flux they receive); the relevant variables keep their exact
% Newton step.
n = numel(y);
neg = (y < floor_v) & (y_old < floor_v);
neg(1:Ns) = false;
if ~any(neg)
    return
end
[i, j, v] = find(Jw);
drop = neg(i) & neg(j) & (i ~= j);
Jw = sparse(i(~drop), j(~drop), v(~drop), n, n);
end


function [r, sc, merit] = local_res(w, y_old, dt, F, gross, floor_v)
y = exp(w);
sc = 1./(y + y_old + dt*gross + 1e-300);
r = sc.*(y - y_old - dt*F);
relevant = y > floor_v | y_old > floor_v;
merit = sum(r(relevant).^2);
end


function [F, Jw, gross] = local_rhs(w, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, needJac)
% dy/dt and its Jacobian w.r.t. w = ln y (y = [species; precipitate variables])
n = numel(w);
y = exp(w);
c = y(1:Ns);
lnc = w(1:Ns);
[del, ddel] = carrier_degeneracy(lnc(icar) - model.lnN(icar), model.car_is_band, model.car_degen, conditions);
rx = model.rx;
[Ef, Eb, rate, Rp, grossR, sR] = kinetic_reaction_rates(rx, c, lnc, del);
F = zeros(n, 1);
gross = zeros(n, 1);
F(1:Ns) = Rp;
gross(1:Ns) = grossR;
% sinks
sf = exp(min(skT.lkf + lnc(skT.sp) - skT.nu.*local_pick(del, skT.car), 690));
sb = exp(min(skT.lkb + skT.nu.*local_pick(lnc, skT.car), 690));
sr = sf - sb;
F(skT.sp) = F(skT.sp) - sr;
gross(skT.sp) = gross(skT.sp) + sf + sb;
hasCar = skT.car > 0;
F(1:Ns) = F(1:Ns) + accumarray(skT.car(hasCar), skT.nu(hasCar).*sr(hasCar), [Ns 1]);
gross(1:Ns) = gross(1:Ns) + accumarray(skT.car(hasCar), skT.nu(hasCar).*(sf(hasCar) + sb(hasCar)), [Ns 1]);
% precipitates
hasP = ~isempty(precips_cells);
if hasP
    z = y(Ns+1:end);
    [Fc, Fz, Jcc, Jcz, Jzc, Jzz, ~, Gc, Gz] = precips_rates(precips_cells, precips_data, model, lnc, del, ddel, z, kbb, needJac);
    F(1:Ns) = F(1:Ns) + Fc;
    F(Ns+1:end) = Fz;
    gross(1:Ns) = gross(1:Ns) + Gc;
    gross(Ns+1:end) = Gz;
end
if ~needJac
    Jw = [];
    return
end
% reaction network
[vRR, vMt] = kinetic_reaction_jacobian(rx, Ef, Eb, rate, sR, ddel);
Jc = sparse(rx.tri.i, rx.tri.k, vRR, Ns, Ns);
if rx.nmed > 0
    Jc = Jc + sparse(rx.mt.i, rx.mt.m, vMt.*c(rx.mt.m), Ns, Ns);
end
% sinks: d/d ln c
dsp = -sf;
dcar_f = sf.*skT.nu.*local_pick(ddel, skT.car);
dcar_b = skT.nu.*sb;
ii = [skT.sp; skT.sp(hasCar); skT.car(hasCar); skT.car(hasCar)];
jj = [skT.sp; skT.car(hasCar); skT.sp(hasCar); skT.car(hasCar)];
vv = [dsp; dcar_f(hasCar) + dcar_b(hasCar); skT.nu(hasCar).*sf(hasCar); skT.nu(hasCar).*(-dcar_f(hasCar) - dcar_b(hasCar))];
Jc = Jc + sparse(ii, jj, vv, Ns, Ns);
if hasP
    zz = y(Ns+1:end);
    nz = numel(zz);
    Jw = [Jc + Jcc, Jcz*spdiags(zz, 0, nz, nz); Jzc, Jzz*spdiags(zz, 0, nz, nz)];
else
    Jw = Jc;
end
end


function v = local_pick(x, idx)
v = zeros(numel(idx), 1);
has = idx > 0;
v(has) = x(idx(has));
end


function sk = local_sinks(model, closed)
% defect chargestates that can reach the fixed sinks: mobile ones made
% only of open elements.  X^q -> |q| holes (q > 0) or electrons (q < 0)
sp = find(model.carrier == 0);
keep = ~any(abs(model.dm(sp, closed)) > 0, 2);
sp = sp(keep);
sk.sp = sp(:);
q = model.q(sp);
sk.nu = abs(q(:));
sk.car = zeros(numel(sp), 1);
sk.car(q > 0) = model.ih;
sk.car(q < 0) = model.ie;
end


function skT = local_sinks_at_T(sk, model, conditions, T, mu, k2)
kT = conditions.kB*T;
skT = sk;
D = model.D(sk.sp);
mu_ = mu;
mu_(~isfinite(mu_)) = 0;
active = D > 0 & k2 > 0;
skT.lkf = -Inf(numel(sk.sp), 1);
skT.lkf(active) = log(D(active)*k2);
lNc = local_pick(model.lnN, sk.car);
gc = local_pick(model.g, sk.car);
dG = sk.nu.*gc + model.dm(sk.sp, :)*mu_(:) - model.g(sk.sp);
skT.lkb = skT.lkf + model.lnN(sk.sp) - sk.nu.*lNc + dG/kT;
end


function [cv, zv, T, EF, kbb] = local_record(y, Ns, model, conditions, T, precips_cells, k2, hasP, precips_data)
cv = y(1:Ns);
zv = y(Ns+1:end);
kT = conditions.kB*T;
ie = model.ie;
x = log(cv(ie)) - model.lnN(ie);
[del, ~] = carrier_degeneracy(x, true, 1, conditions);
EF = model.car_E(ie) + kT*(x + del);
kbb = sqrt(k2);
if hasP
    kbb = precips_sink_strength(precips_cells, precips_data, zv, k2);
end
end


function T = local_T(conditions, t)
T = interp1(conditions.kSQ_time, conditions.kSQ_T, min(max(t, conditions.kSQ_time(1)), conditions.kSQ_time(end)));
end


function mu = local_mu(conditions, T)
Tg = conditions.kSQ_mu_T(:);
M = conditions.kSQ_mu;
if numel(Tg) == 1
    mu = M(1, :);
    return
end
Tc = min(max(T, min(Tg)), max(Tg));
mu = zeros(1, size(M, 2));
for k = 1:size(M, 2)
    col = M(:, k);
    if all(isnan(col))
        mu(k) = NaN;
    elseif all(isinf(col))
        mu(k) = col(1);
    else
        mu(k) = interp1(Tg, col, Tc);
    end
end
end


function [fixed_el, fixed_tot] = local_fixed(conditions, defects)
fixed_el = zeros(1, 0);
fixed_tot = zeros(1, 0);
if isfield(conditions, 'fixed_element_names')
    for k = 1:numel(conditions.fixed_element_names)
        kk = find(strcmp(defects.element_names, conditions.fixed_element_names{k}));
        fixed_el(end+1) = kk(1);
        fixed_tot(end+1) = conditions.fixed_element_concs(k);
    end
end
end


function opt = local_options(conditions)
opt.k2_other = 0;
if isfield(conditions, 'kSQ_slab_thickness') && ~isempty(conditions.kSQ_slab_thickness) && isfinite(conditions.kSQ_slab_thickness)
    opt.k2_other = pi^2/conditions.kSQ_slab_thickness^2;
end
if isfield(conditions, 'kSQ_k2_extra')
    opt.k2_other = opt.k2_other + conditions.kSQ_k2_extra;
end
opt.init = local_get(conditions, 'kSQ_init', 'equilibrium');
t0 = conditions.kSQ_time(1);
t1 = conditions.kSQ_time(end);
opt.t_out = local_get(conditions, 'kSQ_t_out', linspace(t0, t1, 300));
opt.dT_max = local_get(conditions, 'kSQ_dT_max', 2);
opt.dlnc_max = local_get(conditions, 'kSQ_dlnc_max', 1);
opt.c_floor = local_get(conditions, 'kSQ_c_floor', 1e-10);
opt.precips_rel_floor = local_get(conditions, 'kSQ_precips_rel_floor', 1e-14);
opt.tol = local_get(conditions, 'kSQ_newton_tol', 1e-10);
opt.dt0 = local_get(conditions, 'kSQ_dt0', 1e-12);
opt.maxit = local_get(conditions, 'kSQ_newton_maxit', 25);
opt.eqflag = local_get(conditions, 'kSQ_equilibrium_flag', 'On');
opt.debug = local_get(conditions, 'kSQ_debug', false);
opt.verbose = local_get(conditions, 'kSQ_verbose', 0);
end


function v = local_get(s, f, dflt)
v = dflt;
if isfield(s, f)
    v = s.(f);
end
end
