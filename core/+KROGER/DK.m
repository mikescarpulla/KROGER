function sol = DK(conditions, defects, rxns, precips, dbt_params)
% KROGER.DK - 0D defect kinetics.  Integrates the concentrations of all
% carriers, defect chargestates and (optionally) precipitate size
% distributions in time, using only local processes:
%   - the reaction network of the rxns database (capture/emission, complex
%     formation, Frenkel pairs, ...; kinetic_network),
%   - diffusion to fixed sinks (free surfaces, dislocations) as reactions
%     with the ambient reservoir:  X^q -> (atoms of X at mu_ambient) + |q| carriers,
%     rate = D_X*k2*c_X, reverse by detailed balance,
%   - nucleation, growth and dissolution of precipitates (precips, precips_new),
%   - generation sources (conditions.DK_generation): species created at a
%     given rate, e.g. electron-hole pairs, Frenkel pairs (radiation damage)
%     or implanted atoms with their carriers,
%   - illumination (dbt_params, the trap <-> band optics package dbt_*):
%     photoionization of traps (trap -> CB, VB -> trap) and its stimulated
%     reverse, and band-to-band generation, for the photon flux of
%     dbt_params.light.
% Charge is conserved by every process, so the Fermi level follows from the
% carriers without a separate neutrality condition.  Problems built on DK:
% KROGER.SQ (sequential quenching: continuous cooling from equilibrium),
% radiation damage, illumination, ion implantation, relaxation of any
% initial state.
%
% The temperature, the defect generation and the light's time table are the
% fields that the 1D solvers read too (T_anneal, with T_anneal_times_s for a
% history; defect_generation; light_times_s and light_factors), on the run's
% own clock (the times of DK_time).  Each table is piecewise linear and held
% at its end values outside its times (a time listed twice is a step,
% left-continuous).  The old names (DK_T, DK_generation, DK_light_time and
% DK_light_intensity) still work as before, with a note (warning
% KROGER:DK:old_name) that points to the shared name.  DK_T, where given,
% wins over T_anneal (which the material setups also set), so old problem
% files run unchanged; giving both names for the generation or the light is
% an error.
%
% Temperature and ambient (conditions):
%   DK_time                the run's start and end times (s)
%   T_anneal, T_anneal_times_s   temperature (K), or its history with the
%                          times (s); one T_anneal with no times is
%                          isothermal.  Old name: DK_T on the times of DK_time.
%   DK_mu_T, DK_mu         ambient element chemical potentials vs T
%                          (numel(DK_mu_T) x num_elements, eV;
%                          ambient_mu_table); -Inf for absent elements, NaN
%                          for elements that cannot leave or enter (their
%                          totals are fixed by fixed_element_names /
%                          fixed_element_concs).  Without DK_mu every
%                          element is closed and there are no sinks.
%   DK_slab_thickness      L (cm) of a slab with both faces as sinks:
%                          k2 = pi^2/L^2 (empty or Inf: no surface sink)
%   DK_k2_extra            other fixed sink strength (cm^-2), default 0
% Initial state:
%   DK_init                'equilibrium' (default): equilibrium at T(1) with
%                          the ambient; 'fullquench': equilibrium at
%                          DK_init_T with the ambient, defect totals frozen,
%                          chargestates and carriers re-equilibrated at T(1)
%                          (e.g. a grown crystal at room temperature);
%                          'user': DK_init_c (one entry per species, in the
%                          order of sol.names)
%   DK_init_T              temperature of the 'fullquench' equilibrium (K)
%   DK_init_precips        optional initial precipitate cell populations
%                          (nz x 1, e.g. seeds; default: the embryo
%                          distribution in equilibrium with the monomers)
% Generation (conditions.defect_generation: a struct, struct array or cell
% array, the same field as D3RP_defect_generation_setup.m): species (names
% made, each at rate_cm3_s), rate_cm3_s (cm^-3 s^-1: one number or one per
% species; no net charge), times_s and factors (relative rate in time,
% default 1), name.  No depth profile in 0D.
% Old name: conditions.DK_generation (struct array, DK_generation_source):
%   name, species (cell array of species names, e.g. {'e^{-}', 'h^{+}'}),
%   coefficients (how many of each are created per event), time, rate
%   (events cm^-3 s^-1, piecewise linear in time; rate outside the time
%   range is zero; a scalar rate with empty time is always on).  The created
%   species must carry no net charge.
% Illumination (needs dbt_params and the dbt_* functions on the path):
%   DK_optical_transitions  struct array: occupied, empty (species names: the
%                          trap with and without the extra electron), and
%                          optional trap (fields overriding dbt_params.trap,
%                          e.g. S, hw0, wv, g) and EI_TC (zero-phonon
%                          ionization energy to the CB, eV; default from the
%                          KROGER energies of the two chargestates)
%   DK_band_to_band        'On': band-to-band generation by the light
%   light_times_s, light_factors   scale factor of the light vs time
%                          (piecewise linear, held outside the table; default
%                          1 at all times).  Old names: DK_light_time,
%                          DK_light_intensity (zero outside the table)
%   DK_light_T             temperatures at which the optical rates are
%                          computed (default: the temperature of an isothermal
%                          run, else 8 points over the T range)
% Numerics: DK_t_out (output times, default 300 points), DK_dT_max (2 K),
%   DK_dlnc_max (1), DK_c_floor (1e-10 cm^-3; species below it do not limit
%   the step), DK_precips_rel_floor (1e-14; the same for precipitate
%   variables, relative to the units in monomers + precipitates),
%   DK_newton_tol (1e-10), DK_dt0 (1e-12 s), DK_verbose (print every n steps,
%   0 = quiet), DK_equilibrium_flag ('On': also the equilibrium state at
%   every output T, for comparison; needs DK_mu)
% precips: precipitate definitions (struct array of precips_new), or [] for none.
% dbt_params: the params struct of the dbt optics package (bands, trap,
%   light), or [] for no light.  DK sets T, the carrier densities (a
%   nondegenerate reference) and switches off the internal blackbody field,
%   so the optical rates are those of the external light only (the thermal
%   ones are in the reaction network).
% Output sol: t, T, EF, c (species x times), names, Cfam (defect families),
%   element_totals_defects, c_equilibrium/EF_equilibrium (DK_equilibrium_flag),
%   generation_rates (sources x times, events cm^-3 s^-1), light_intensity,
%   optical (the optical rate constants at DK_light_T) and, with precipitates,
%   z (cell number densities, cm^-3), precips_number, precips_units,
%   precips_mean_size, precips_mean_radius_nm (types x times) and
%   precips_size_grid for size distributions
%   (precips_size_distribution(sol.precips_size_grid, sol.z(:, k), p)).
if nargin < 4
    precips = [];
end
if nargin < 5
    dbt_params = [];
end
hasAmbient = isfield(conditions, 'DK_mu_T') && isfield(conditions, 'DK_mu');
temperature = local_temperature(conditions);
if ~hasAmbient
    % a closed crystal: every element keeps its total, no sinks
    conditions.DK_mu_T = temperature.T(1);
    conditions.DK_mu = NaN(1, defects.num_elements);
end
opt = local_options(conditions, hasAmbient, temperature);
t0 = conditions.DK_time(1);
t_end = conditions.DK_time(end);
T0 = local_T(temperature, t0);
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
c = local_initial_state(model, defects, conditions, opt, T0, mu0, fixed_el, fixed_tot);

%% generation sources and illumination
sources = local_sources(conditions, model);
light = local_light(conditions, defects, model, dbt_params, opt);
breakpoints = unique([sources.breakpoints light.breakpoints]);
breakpoints = breakpoints(breakpoints > t0 & breakpoints < t_end);
c = max(c, 1e-300);
z = zeros(nz, 1);
if hasP
    z = precips_initial(precips_cells, precips, model, conditions, T0, c);
    if isfield(conditions, 'DK_init_precips') && ~isempty(conditions.DK_init_precips)
        z = max(z, conditions.DK_init_precips(:));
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
    dTdt = abs(local_T(temperature, min(t + 1e-9*max(1, t), t_end)) - local_T(temperature, t))/(1e-9*max(1, t));
    if dTdt > 0
        dt = min(dt, opt.dT_max/dTdt);
    end
    dt = min(dt, t_end - t);
    if io <= nout && t + dt > t_out(io)
        dt = t_out(io) - t;
    end
    next_break = breakpoints(find(breakpoints > t*(1 + 1e-12), 1));
    if ~isempty(next_break) && t + dt > next_break
        dt = next_break - t;
    end
    t_new = t + dt;
    T_new = local_T(temperature, t_new);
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
    src = local_sources_now(sources, light, t_new, T_new);
    [w_new, ok, nit] = local_newton(w, y_old, dt, model, conditions, skT, precips_cells, precips_data, kbb, opt, Ns, K, icar, floor_v, src);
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
            error('KROGER.DK: time step underflow at t = %g s, T = %g K', t, T_new)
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
        fprintf('KROGER.DK: step %d  t = %.4e s  T = %.1f K  dt = %.3e s  rejected %d  Newton its %d  max dln %.2e at %d (%.3e)\n', nsteps, t, T_new, dt, nrej, nit, dwv(iw), iw, exp(w_new(iw)));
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
sol.problem = 'DK';
sol.t = t_out;
sol.T = T_out;
sol.names = model.names;
sol.q = model.q;                            % charge of every species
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
sol.generation_names = {sources.list.name};
sol.generation_rates = zeros(numel(sources.list), nout);
sol.light_intensity = zeros(1, nout);
for k = 1:nout
    sol.generation_rates(:, k) = local_source_rates(sources, t_out(k));
    sol.light_intensity(k) = local_intensity(light, t_out(k));
end
sol.optical = light.table;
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


function [w, ok, it] = local_newton(w, y_old, dt, model, conditions, skT, precips_cells, precips_data, kbb, opt, Ns, K, icar, floor_v, src)
% backward Euler step: y(w) - y_old - dt*F(y(w)) = 0, Newton in w = ln y,
% residual scaled by the turnover of each variable, backtracking line search
% on the scaled residual of the relevant variables
ok = false;
n = numel(w);
[F, Jw, gross] = local_rhs(w, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, true, src);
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
        [F, Jw_try, gross] = local_rhs(w_try, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, true, src);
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


function [F, Jw, gross] = local_rhs(w, model, conditions, skT, precips_cells, precips_data, kbb, Ns, K, icar, needJac, src)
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
[sb, occupancy] = local_site_limited_sink_back_rate(skT, model, lnc, del);
sr = sf - sb;
F(skT.sp) = F(skT.sp) - sr;
gross(skT.sp) = gross(skT.sp) + sf + sb;
hasCar = skT.car > 0;
F(1:Ns) = F(1:Ns) + accumarray(skT.car(hasCar), skT.nu(hasCar).*sr(hasCar), [Ns 1]);
gross(1:Ns) = gross(1:Ns) + accumarray(skT.car(hasCar), skT.nu(hasCar).*(sf(hasCar) + sb(hasCar)), [Ns 1]);
% generation sources and band-to-band light: constant in y
if ~isempty(src.index)
    F(1:Ns) = F(1:Ns) + accumarray(src.index(:), src.values(:), [Ns 1]);
    gross(1:Ns) = gross(1:Ns) + accumarray(src.index(:), src.magnitudes(:), [Ns 1]);
end
% optical transitions: occupied -> empty + e (k_TC), empty + e -> occupied
% (stimulated, k_CT*n), empty -> occupied + h (k_VT), occupied + h -> empty
% (stimulated, k_TV*p)
hasOptical = ~isempty(src.occupied);
if hasOptical
    ie = model.ie;
    ih = model.ih;
    c_occupied = c(src.occupied);
    c_empty = c(src.empty);
    r1 = src.k_TC.*c_occupied;
    r2 = src.k_CT.*c(ie).*c_empty;
    r3 = src.k_VT.*c_empty;
    r4 = src.k_TV.*c(ih).*c_occupied;
    to_empty = r1 - r2 - r3 + r4;
    F(1:Ns) = F(1:Ns) + accumarray(src.empty, to_empty, [Ns 1]) - accumarray(src.occupied, to_empty, [Ns 1]);
    F(ie) = F(ie) + sum(r1 - r2);
    F(ih) = F(ih) + sum(r3 - r4);
    turnover = r1 + r2 + r3 + r4;
    gross(1:Ns) = gross(1:Ns) + accumarray(src.empty, turnover, [Ns 1]) + accumarray(src.occupied, turnover, [Ns 1]);
    gross(ie) = gross(ie) + sum(r1 + r2);
    gross(ih) = gross(ih) + sum(r3 + r4);
end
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
% the site limit makes the back rate grow more slowly with the carriers:
% d ln sb / d ln c_car = nu - occupancy*nu*(1 + d del / d ln c_car)
dcar_b = skT.nu.*sb - occupancy.*skT.nu.*(1 + local_pick(ddel, skT.car)).*sb;
ii = [skT.sp; skT.sp(hasCar); skT.car(hasCar); skT.car(hasCar)];
jj = [skT.sp; skT.car(hasCar); skT.sp(hasCar); skT.car(hasCar)];
vv = [dsp; dcar_f(hasCar) + dcar_b(hasCar); skT.nu(hasCar).*sf(hasCar); skT.nu(hasCar).*(-dcar_f(hasCar) - dcar_b(hasCar))];
Jc = Jc + sparse(ii, jj, vv, Ns, Ns);
if hasOptical
    Jc = Jc + local_optical_jacobian(src, r1, r2, r3, r4, ie, ih, Ns);
end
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


function [sb, occupancy] = local_site_limited_sink_back_rate(skT, model, lnc, del)
% Back rate of the sink reactions (the sinks making each species from the
% ambient and the carriers), limited by the sites of the species.
% The sink reaction is kf*(c - c_b) per unit volume (kf = D k^2, mean-field
% diffusion to sinks held at the ambient equilibrium c_b).  With dilute
% (Boltzmann) statistics c_b = kb n^nu exp(nu*del)/kf, which exceeds the site
% density N of the species when the carriers are far from the ambient's
% equilibrium (e.g. an n-type wafer put in an O-rich ambient makes V_Ga with
% E_F near E_c).  The sites limit it: c_b' = c_b/(1 + c_b/N), a Langmuir
% (Fermi-Dirac) occupancy of the sites, the same as c_b when c_b << N.
% Returns the back rate kf*exp(-nu*del)*c_b' and the occupancy c_b'/N =
% a/(1 + a) with a = c_b/N.
active = isfinite(skT.lkf);
sb = zeros(numel(skT.sp), 1);
occupancy = zeros(numel(skT.sp), 1);
if ~any(active)
    return
end
carrier_ln_c = local_pick(lnc, skT.car);
carrier_del = local_pick(del, skT.car);
ln_back = skT.lkb(active) + skT.nu(active).*carrier_ln_c(active);
ln_a = ln_back - skT.lkf(active) + skT.nu(active).*carrier_del(active) - model.lnN(skT.sp(active));
% a/(1 + a) and ln(1 + a) without overflow
occupancy(active) = 0.5*(1 + tanh(0.5*ln_a));
ln_one_plus_a = max(ln_a, 0) + log1p(exp(-abs(ln_a)));
sb(active) = exp(min(ln_back - ln_one_plus_a, 690));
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


function c = local_initial_state(model, defects, conditions, opt, T0, mu0, fixed_el, fixed_tot)
% concentrations of all species at the start of the run
if strcmp(opt.init, 'user')
    c = conditions.DK_init_c(:);
    if numel(c) ~= model.Ns
        error('KROGER.DK: DK_init_c needs one concentration per species (%d, see sol.names)', model.Ns)
    end
    return
end
if any(strcmp(opt.init, {'equilibrium', 'fullquench'})) && all(isnan(conditions.DK_mu(:)))
    error('KROGER.DK: DK_init = ''%s'' needs the ambient (DK_mu_T, DK_mu)', opt.init)
end
if strcmp(opt.init, 'equilibrium')
    eq = kinetic_equilibrium(model, conditions, T0, mu0, fixed_el, fixed_tot);
    c = eq.c;
elseif strcmp(opt.init, 'fullquench')
    T_init = opt.init_T;
    model_init = kinetic_network_at_T(model, defects, conditions, T_init);
    eq = kinetic_equilibrium(model_init, conditions, T_init, local_mu(conditions, T_init), fixed_el, fixed_tot);
    Cfam = zeros(numel(model.fam_names), 1);
    for f = 1:numel(model.fam_names)
        Cfam(f) = sum(eq.c(model.fam_members{f}));
    end
    fq = kinetic_fullquench(model, conditions, T0, Cfam);
    c = fq.c;
else
    error('KROGER.DK: unknown DK_init ''%s'' (equilibrium, fullquench or user)', opt.init)
end
end


function sources = local_sources(conditions, model)
% generation sources: species indices, coefficients and rate tables, from
% conditions.defect_generation (shared with the 1D solvers; uniform in 0D)
% or the old DK_generation
sources.list = struct('name', {}, 'index', {}, 'coefficients', {}, 'time', {}, 'rate', {}, 'held', {});
sources.breakpoints = zeros(1, 0);
entries = local_generation_entries(conditions);
has_old = isfield(conditions, 'DK_generation') && ~isempty(conditions.DK_generation);
if ~isempty(entries) && has_old
    error('KROGER.DK: give the defect generation once, as defect_generation (DK_generation is the old name)')
end
depth_fields = {'profile_x_um', 'profile_values', 'x_from_um', 'x_to_um'};
for k = 1:numel(entries)
    entry = entries{k};
    label = sprintf('conditions.defect_generation{%d}', k);
    for field_index = 1:numel(depth_fields)
        if isfield(entry, depth_fields{field_index})
            error('KROGER.DK: %s.%s: a 0D run has no depth; leave out the depth profile (the rate is the same everywhere)', label, depth_fields{field_index})
        end
    end
    species_names = {};
    if isfield(entry, 'species')
        species_names = entry.species;
    end
    if ischar(species_names)
        species_names = {species_names};
    end
    if isempty(species_names)
        error('KROGER.DK: %s.species: name the species made', label)
    end
    index = zeros(1, numel(species_names));
    for j = 1:numel(species_names)
        index(j) = local_species_index(model, species_names{j});
    end
    rate = NaN;
    if isfield(entry, 'rate_cm3_s')
        rate = double(entry.rate_cm3_s(:)');
    end
    if isscalar(rate)
        rate = repmat(rate, 1, numel(index));
    end
    if numel(rate) ~= numel(index) || any(~isfinite(rate)) || any(rate < 0)
        error('KROGER.DK: %s.rate_cm3_s: one rate >= 0 (cm^-3 s^-1), or one per species', label)
    end
    name = sprintf('source %d', k);
    if isfield(entry, 'name')
        name = entry.name;
    end
    net_charge = sum(rate.*model.q(index)');
    if abs(net_charge) > 1e-12*max(max(rate), 1e-300)
        error('KROGER.DK: generation source %s creates a net charge of %g cm^-3 s^-1', name, net_charge)
    end
    time = zeros(1, 0);
    factors = 1;
    if isfield(entry, 'times_s')
        time = double(entry.times_s(:)');
        factors = NaN;
        if isfield(entry, 'factors')
            factors = double(entry.factors(:)');
        end
        bad = isempty(time) || numel(factors) ~= numel(time) || any(diff(time) < 0) || any(~isfinite(factors)) || any(factors < 0);
        if bad
            error('KROGER.DK: %s.times_s, factors: nondecreasing times (s) and as many factors >= 0', label)
        end
    end
    % the reported rate is the largest of the species
    rate_reference = max(max(rate), 1e-300);
    item.name = name;
    item.index = index;
    item.coefficients = rate/rate_reference;
    item.time = time;
    item.rate = factors*rate_reference;
    item.held = true;
    sources.list(end+1) = item;
    sources.breakpoints = [sources.breakpoints time];
end
if ~has_old
    return
end
local_note_old_name('DK_generation', 'defect_generation');
for k = 1:numel(conditions.DK_generation)
    entry = conditions.DK_generation(k);
    species = cellstr(entry.species);
    index = zeros(1, numel(species));
    for j = 1:numel(species)
        index(j) = local_species_index(model, species{j});
    end
    coefficients = entry.coefficients(:)';
    net_charge = sum(coefficients.*model.q(index)');
    if abs(net_charge) > 1e-12
        error('KROGER.DK: generation source %s creates a net charge of %g per event', entry.name, net_charge)
    end
    item.name = entry.name;
    item.index = index;
    item.coefficients = coefficients;
    item.time = entry.time(:)';
    item.rate = entry.rate(:)';
    item.held = false;
    if isempty(item.time) && ~isscalar(item.rate)
        error('KROGER.DK: generation source %s: give a time for every rate', entry.name)
    end
    sources.list(end+1) = item;
    sources.breakpoints = [sources.breakpoints item.time];
end
end


function rates = local_source_rates(sources, t)
% events cm^-3 s^-1 of every source at time t
rates = zeros(numel(sources.list), 1);
for k = 1:numel(sources.list)
    if sources.list(k).held
        rates(k) = local_held_table(sources.list(k).time, sources.list(k).rate, t);
    else
        rates(k) = local_table(sources.list(k).time, sources.list(k).rate, t);
    end
end
end


function entries = local_generation_entries(conditions)
% the entries of conditions.defect_generation (struct, struct array or cell)
entries = {};
if ~isfield(conditions, 'defect_generation') || isempty(conditions.defect_generation)
    return
end
value = conditions.defect_generation;
if iscell(value)
    for k = 1:numel(value)
        if ~isempty(value{k})
            entries{end+1} = value{k};
        end
    end
    return
end
for k = 1:numel(value)
    entries{end+1} = value(k);
end
end


function value = local_held_table(time, values, t)
% piecewise-linear table held at its end values outside its times; a time
% listed twice is a step, left-continuous (as the 1D solvers' tables)
if isempty(time) || t <= time(1)
    value = values(1);
    return
end
if t > time(end)
    value = values(end);
    return
end
k = find(time >= t, 1);
if t == time(k)
    value = values(k);
    return
end
value = values(k-1) + (values(k) - values(k-1))*(t - time(k-1))/(time(k) - time(k-1));
end


function value = local_table(time, values, t)
% piecewise-linear table, zero outside its time range; a scalar without
% times is constant
if isempty(time)
    value = values(1);
    return
end
if t < time(1) || t > time(end)
    value = 0;
    return
end
if numel(time) == 1
    value = values(1);
    return
end
value = interp1(time, values, t);
end


function light = local_light(conditions, defects, model, dbt_params, opt)
% optical rate constants vs T from the dbt package (external light only)
light.on = false;
light.table = struct([]);
light.breakpoints = zeros(1, 0);
light.time = [];
light.intensity = 1;
light.held = false;
transitions = struct([]);
if isfield(conditions, 'DK_optical_transitions')
    transitions = conditions.DK_optical_transitions;
end
hasBandToBand = isfield(conditions, 'DK_band_to_band') && strcmp(conditions.DK_band_to_band, 'On');
if isempty(transitions) && ~hasBandToBand
    return
end
if isempty(dbt_params)
    error('KROGER.DK: optical transitions or band-to-band generation need dbt_params (the dbt optics package)')
end
light.on = true;
light.ie = model.ie;
light.ih = model.ih;
has_new_table = local_given(conditions, 'light_times_s');
if has_new_table && isfield(conditions, 'DK_light_time')
    error('KROGER.DK: give the light''s time table once, as light_times_s and light_factors (DK_light_time and DK_light_intensity are the old names)')
end
if has_new_table
    light.time = double(conditions.light_times_s(:)');
    light.intensity = NaN;
    if isfield(conditions, 'light_factors')
        light.intensity = double(conditions.light_factors(:)');
    end
    bad = numel(light.intensity) ~= numel(light.time) || any(diff(light.time) < 0) || any(~isfinite(light.intensity)) || any(light.intensity < 0);
    if bad
        error('KROGER.DK: light_times_s, light_factors: nondecreasing times (s) and as many factors >= 0')
    end
    light.held = true;
    light.breakpoints = light.time;
elseif isfield(conditions, 'DK_light_time')
    local_note_old_name('DK_light_time and DK_light_intensity', 'light_times_s and light_factors');
    light.time = conditions.DK_light_time(:)';
    light.intensity = conditions.DK_light_intensity(:)';
    light.breakpoints = light.time;
end
T_grid = opt.light_T;
num_T = numel(T_grid);
num_transitions = numel(transitions);
table.T = T_grid(:)';
table.occupied = zeros(1, num_transitions);
table.empty = zeros(1, num_transitions);
for j = 1:num_transitions
    table.occupied(j) = local_species_index(model, transitions(j).occupied);
    table.empty(j) = local_species_index(model, transitions(j).empty);
    if model.q(table.empty(j)) - model.q(table.occupied(j)) ~= 1
        error('KROGER.DK: optical transition %s -> %s must remove one electron', transitions(j).occupied, transitions(j).empty)
    end
end
table.k_TC = zeros(num_T, num_transitions);
table.k_CT = zeros(num_T, num_transitions);
table.k_VT = zeros(num_T, num_transitions);
table.k_TV = zeros(num_T, num_transitions);
table.G_band_to_band = zeros(num_T, 1);
for iT = 1:num_T
    model_T = kinetic_network_at_T(model, defects, conditions, T_grid(iT));
    rates = DK_light_rates(model_T, conditions, T_grid(iT), dbt_params, transitions, hasBandToBand);
    table.k_TC(iT, :) = rates.k_TC;
    table.k_CT(iT, :) = rates.k_CT;
    table.k_VT(iT, :) = rates.k_VT;
    table.k_TV(iT, :) = rates.k_TV;
    table.G_band_to_band(iT) = rates.G_band_to_band;
end
light.table = table;
end


function intensity = local_intensity(light, t)
intensity = 0;
if ~light.on
    return
end
intensity = 1;
if isempty(light.time)
    return
end
if light.held
    intensity = local_held_table(light.time, light.intensity, t);
else
    intensity = local_table(light.time, light.intensity, t);
end
end


function src = local_sources_now(sources, light, t, T)
% source terms at time t and temperature T, in the form local_rhs uses
rates = local_source_rates(sources, t);
src.occupied = zeros(0, 1);
src.empty = zeros(0, 1);
index = [sources.list.index];
values = zeros(1, 0);
magnitudes = zeros(1, 0);
for k = 1:numel(sources.list)
    values = [values rates(k)*sources.list(k).coefficients];
    magnitudes = [magnitudes rates(k)*abs(sources.list(k).coefficients)];
end
intensity = local_intensity(light, t);
if light.on && intensity > 0
    table = light.table;
    G = intensity*local_interp_T(table.T, table.G_band_to_band, T);
    if G > 0
        index = [index light.ie light.ih];
        values = [values G G];
        magnitudes = [magnitudes G G];
    end
    if ~isempty(table.occupied)
        src.occupied = table.occupied(:);
        src.empty = table.empty(:);
        src.k_TC = intensity*local_interp_T(table.T, table.k_TC, T)';
        src.k_CT = intensity*local_interp_T(table.T, table.k_CT, T)';
        src.k_VT = intensity*local_interp_T(table.T, table.k_VT, T)';
        src.k_TV = intensity*local_interp_T(table.T, table.k_TV, T)';
    end
end
src.index = index;
src.values = values;
src.magnitudes = magnitudes;
end


function value = local_interp_T(T_grid, table, T)
% rate constants between the temperatures of the table: linear in ln(k)
if numel(T_grid) == 1
    value = table(1, :);
    return
end
Tc = min(max(T, min(T_grid)), max(T_grid));
value = zeros(1, size(table, 2));
for column = 1:size(table, 2)
    k = table(:, column);
    if all(k > 0)
        value(column) = exp(interp1(T_grid(:), log(k), Tc));
    else
        value(column) = interp1(T_grid(:), k, Tc);
    end
end
end


function J = local_optical_jacobian(src, r1, r2, r3, r4, ie, ih, Ns)
% d/d ln c of the optical terms (r1, r3 first order in the trap; r2, r4 also
% in the carrier)
occupied = src.occupied;
empty = src.empty;
n_tr = numel(occupied);
ie_v = ie*ones(n_tr, 1);
ih_v = ih*ones(n_tr, 1);
% rows: species whose dF changes; columns: ln c of what the rate depends on
rows = [empty; occupied; ie_v; ...
        empty; occupied; ie_v; empty; occupied; ie_v; ...
        empty; occupied; ih_v; ...
        empty; occupied; ih_v; empty; occupied; ih_v];
columns = [occupied; occupied; occupied; ...
           ie_v; ie_v; ie_v; empty; empty; empty; ...
           empty; empty; empty; ...
           ih_v; ih_v; ih_v; occupied; occupied; occupied];
values = [r1; -r1; r1; ...
          -r2; r2; -r2; -r2; r2; -r2; ...
          -r3; r3; r3; ...
          r4; -r4; -r4; r4; -r4; -r4];
J = sparse(rows, columns, values, Ns, Ns);
end


function index = local_species_index(model, name)
% index of a species by its name; e/n and h/p name the band carriers
aliases = {'e', 'n', 'electron', 'electrons', 'e^{-}'};
if any(strcmp(name, aliases))
    index = model.ie;
    return
end
aliases = {'h', 'p', 'hole', 'holes', 'h^{+}'};
if any(strcmp(name, aliases))
    index = model.ih;
    return
end
index = find(strcmp(model.names, name), 1);
if isempty(index)
    error('KROGER.DK: species %s is not simulated (see the species names of the model)', name)
end
end


function T = local_T(temperature, t)
% the temperature at t: constant, clamped linear interpolation, or (a table
% with a step) the left-continuous held table
if isscalar(temperature.T)
    T = temperature.T;
    return
end
if any(diff(temperature.times) == 0)
    T = local_held_table(temperature.times, temperature.T, t);
    return
end
T = interp1(temperature.times, temperature.T, min(max(t, temperature.times(1)), temperature.times(end)));
end


function temperature = local_temperature(conditions)
% the run's temperature table: DK_T (the old name, on the times of DK_time)
% where given, so old problem files run unchanged (the material setups also
% set T_anneal); else T_anneal, one temperature or a history with
% T_anneal_times_s (the names the 1D solvers read too)
if local_given(conditions, 'DK_T')
    local_note_old_name('DK_T', 'T_anneal with T_anneal_times_s');
    temperature.T = double(conditions.DK_T(:)');
    temperature.times = zeros(1, 0);
    if ~isscalar(temperature.T)
        temperature.times = double(conditions.DK_time(:)');
    end
    return
end
if ~local_given(conditions, 'T_anneal')
    error('KROGER.DK: give the temperature (T_anneal, with T_anneal_times_s for a history)')
end
temperature.T = double(conditions.T_anneal(:)');
temperature.times = zeros(1, 0);
if local_given(conditions, 'T_anneal_times_s')
    temperature.times = double(conditions.T_anneal_times_s(:)');
end
if isempty(temperature.times) && isscalar(temperature.T)
    return
end
times = temperature.times;
T = temperature.T;
bad = numel(times) ~= numel(T) || any(~isfinite(times)) || any(diff(times) < 0) || any(~isfinite(T)) || any(T <= 0);
if bad
    error('KROGER.DK: T_anneal_times_s, T_anneal: nondecreasing times (s) and as many temperatures > 0 (K)')
end
end


function given = local_given(conditions, field)
given = isfield(conditions, field) && ~isempty(conditions.(field));
end


function local_note_old_name(old, new)
% the note for an old DK field name that still works
warning('KROGER:DK:old_name', 'KROGER.DK: %s still works, but the shared name is %s (the field the 1D solvers read too)', old, new)
end


function mu = local_mu(conditions, T)
Tg = conditions.DK_mu_T(:);
M = conditions.DK_mu;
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


function opt = local_options(conditions, hasAmbient, temperature)
opt.k2_other = 0;
if isfield(conditions, 'DK_slab_thickness') && ~isempty(conditions.DK_slab_thickness) && isfinite(conditions.DK_slab_thickness)
    opt.k2_other = pi^2/conditions.DK_slab_thickness^2;
end
if isfield(conditions, 'DK_k2_extra')
    opt.k2_other = opt.k2_other + conditions.DK_k2_extra;
end
opt.init = local_get(conditions, 'DK_init', 'equilibrium');
t0 = conditions.DK_time(1);
t1 = conditions.DK_time(end);
opt.t_out = local_get(conditions, 'DK_t_out', linspace(t0, t1, 300));
opt.dT_max = local_get(conditions, 'DK_dT_max', 2);
opt.dlnc_max = local_get(conditions, 'DK_dlnc_max', 1);
opt.c_floor = local_get(conditions, 'DK_c_floor', 1e-10);
opt.precips_rel_floor = local_get(conditions, 'DK_precips_rel_floor', 1e-14);
opt.tol = local_get(conditions, 'DK_newton_tol', 1e-10);
opt.dt0 = local_get(conditions, 'DK_dt0', 1e-12);
opt.maxit = local_get(conditions, 'DK_newton_maxit', 25);
default_eqflag = 'Off';
if hasAmbient
    default_eqflag = 'On';
end
opt.eqflag = local_get(conditions, 'DK_equilibrium_flag', default_eqflag);
opt.init_T = local_get(conditions, 'DK_init_T', temperature.T(1));
T_range = [min(temperature.T) max(temperature.T)];
default_light_T = T_range(1);
if T_range(2) > T_range(1)
    default_light_T = linspace(T_range(1), T_range(2), 8);
end
opt.light_T = local_get(conditions, 'DK_light_T', default_light_T);
opt.debug = local_get(conditions, 'DK_debug', false);
opt.verbose = local_get(conditions, 'DK_verbose', 0);
end


function v = local_get(s, f, dflt)
v = dflt;
if isfield(s, f)
    v = s.(f);
end
end
