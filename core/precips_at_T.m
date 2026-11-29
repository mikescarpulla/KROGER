function precips_data = precips_at_T(precips_cells, precips, model, conditions, T)
% Temperature-dependent tables of the precipitate kinetics (see precips_new for
% the model): size functions of the capture and emission rates at every
% face between size cells, the precipitate radii for the sink strength, and the log rate
% constants of every attaching monomer and nucleation pair, for the species
% energies of model (built or re-evaluated at the same T).  Derived data only.
%
% Size functions (p = 1, 2 gives rho^p; the rate is h1 + k*h2):
%   tau 1: growth capture on f_N        rho_N^p
%   tau 2: growth emission from f_N+1   rho_N^p*exp(+dGs_N/kBT)
%   tau 3: shrink capture on f_N+1      rho_N+1^p
%   tau 4: shrink emission from f_N     rho_N+1^p*exp(-dGs_N/kBT)
% dGs_N = size-dependent part of G(N+1) - G(N) (interface + E_extra),
% evaluated at the representative transition of each face (precips_setup).
kT = conditions.kB*T;
eV_per_J_m2 = 6.241509074e18/1e4;      % J/m^2 -> eV/cm^2
e2_4pieps0 = 1.439964548e-7;            % e^2/(4 pi eps0) in eV*cm
precips_data = struct([]);
for p = 1:numel(precips_cells)
    e = precips_cells(p);
    d = precips(p);
    t = struct();
    % chemical potential of one unit in the precipitate phase
    hasFn = ~isempty(d.g_unit_function);
    if hasFn
        gu = feval(d.g_unit_function, T);
    elseif numel(d.g_unit_T) == 1
        gu = d.g_unit(1);
    else
        Tc = min(max(T, min(d.g_unit_T)), max(d.g_unit_T));
        gu = interp1(d.g_unit_T, d.g_unit, Tc);
    end
    t.g_unit = gu;
    r1 = (3*d.Omega/(4*pi))^(1/3);
    t.r1 = r1;                       % radius of a one-unit volume (cm)
    r0 = d.capture_r0;
    if isempty(d.gamma)
        % interface energy from the monomer: a size-1 "precipitate" has the
        % excess free energy of the neutral growth monomer over the bulk phase
        jm = local_neutral_monomer(e, model);
        A1g = model.g(jm) - gu;
    else
        A1g = (36*pi)^(1/3)*d.Omega^(2/3)*d.gamma*eV_per_J_m2;   % eV per N^(2/3)
    end
    t.A1g = A1g;
    nX = numel(d.E_extra);
    if nX > e.N_explicit - 1
        error('precips_at_T: E_extra of %s may cover only the explicit sizes 2..N_explicit', d.name)
    end
    Ex = zeros(e.N_explicit + 1, 1);       % Ex(N), 0 above N_explicit
    Ex(2:nX+1) = d.E_extra(:);
    t.Ex = Ex;
    rho = @(x) (3*d.Omega*x/(4*pi)).^(1/3) + r0;
    dGs = @(x) A1g*((x + 1).^(2/3) - x.^(2/3));
    hfun = @(x, dG, tau, pw) local_h(x, dG, tau, pw, rho, kT);
    % size functions at every face (representative transition x -> x+1);
    % the extra energy enters the explicit (unit-width) transitions exactly
    x = e.face_x;
    dG = dGs(x);
    isUnit = abs(e.face_h - 1) < 1e-12 & abs(x - round(x)) < 1e-12;
    xi = round(x(isUnit));
    inEx = xi + 1 <= numel(Ex);
    idxU = find(isUnit);
    dG(idxU(inEx)) = dG(idxU(inEx)) + Ex(xi(inEx) + 1) - Ex(xi(inEx));
    fh = zeros(e.nf, 4, 2);
    for tau = 1:4
        for pw = 1:2
            fh(:, tau, pw) = hfun(x, dG, tau, pw);
        end
    end
    t.face_h = fh;
    % precipitate radii at the cell centres (sink strength)
    t.rho_cell = rho(e.cell_Nc);
    % monomers
    nm = numel(e.mono);
    t.lA = -Inf(nm, 1);
    t.lB = -Inf(nm, 1);
    for m = 1:nm
        j = e.mono(m);
        Dm = model.D(j);
        if ~(Dm > 0)
            continue
        end
        lA = log(4*pi*Dm) - e.mono_Ea(m)/kT;
        nu = e.mono_nu(m);
        cr = e.mono_car(m);
        lNc = 0;
        gc = 0;
        if nu > 0
            lNc = model.lnN(cr);
            gc = model.g(cr);
        end
        t.lA(m) = lA;
        t.lB(m) = lA + model.lnN(j) - nu*lNc + (e.mono_sgn(m)*gu + nu*gc - model.g(j))/kT;
    end
    % nucleation pairs: X_a + X_b -> P_2
    rn = d.nucleation_radius;
    if isempty(rn)
        rn = 2*r1 + r0;
    end
    Np = d.N_sites;
    if isempty(Np)
        Np = 1/d.Omega;
    end
    t.lnNP = log(Np);
    G2 = 2*gu + A1g*2^(2/3) + Ex(2);
    np = numel(e.pair_a);
    t.lK = -Inf(np, 1);
    t.lKb = -Inf(np, 1);
    for x = 1:np
        ja = e.mono(e.pair_a(x));
        jb = e.mono(e.pair_b(x));
        Ds = diffusion_capture_coefficient(model.D_axes(ja, :) + model.D_axes(jb, :));
        if ~(Ds > 0)
            continue
        end
        delta = model.q(ja)*model.q(jb)*e2_4pieps0/(conditions.eps_r*kT*rn);
        fC = max(kinetic_bernoulli(delta), 1e-300);
        lK = log(4*pi*rn*Ds*fC) - max(e.mono_Ea(e.pair_a(x)), e.mono_Ea(e.pair_b(x)))/kT;
        if e.pair_same(x)
            lK = lK + log(0.5);
        end
        nu = e.pair_nu(x);
        cr = e.pair_car(x);
        lNc = 0;
        gc = 0;
        if nu > 0
            lNc = model.lnN(cr);
            gc = model.g(cr);
        end
        t.lK(x) = lK;
        t.lKb(x) = lK + model.lnN(ja) + model.lnN(jb) - log(Np) - nu*lNc + (G2 + nu*gc - model.g(ja) - model.g(jb))/kT;
    end
    if isempty(precips_data)
        precips_data = t;
    else
        precips_data(p) = t;
    end
end
end


function h = local_h(x, dG, tau, pw, rho, kT)
if tau == 1
    h = rho(x).^pw;
elseif tau == 2
    h = rho(x).^pw.*exp(dG/kT);
elseif tau == 3
    h = rho(x + 1).^pw;
else
    h = rho(x + 1).^pw.*exp(-dG/kT);
end
end


function jm = local_neutral_monomer(e, model)
% the neutral growth monomer (or the growth monomer of smallest |q|)
gm = e.mono(e.mono_sgn > 0);
[~, k] = min(abs(model.q(gm)));
jm = gm(k);
end
