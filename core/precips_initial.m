function z = precips_initial(precips_cells, precips, model, conditions, T, c)
% Initial precipitate cell populations: the (constrained) equilibrium
% embryo distribution f_N = N_P*exp(-(G(N) - N*mu_u)/kBT) for the unit
% chemical potential mu_u of the monomers in c (Ns x 1, network species),
% summed over each cell and floored at 1e-250 cm^-3 (log variables).
% Used as the default initial state by kinetic_SQ.
kT = conditions.kB*T;
eV_per_J_m2 = 6.241509074e18/1e4;
ie = model.ie;
x = log(c(ie)) - model.lnN(ie);
[del, ~] = carrier_degeneracy(x, true, 1, conditions);
EF = model.car_E(ie) + kT*(x + del);
precips_data = precips_at_T(precips_cells, precips, model, conditions, T);
nz = sum([precips_cells.nz]);
z = zeros(nz, 1);
for p = 1:numel(precips_cells)
    e = precips_cells(p);
    d = precips(p);
    gm = find(e.mono_sgn > 0);
    [~, ibest] = max(c(e.mono(gm)));
    j = e.mono(gm(ibest));
    mu_u = model.g(j) + model.q(j)*EF + kT*log(c(j)/exp(model.lnN(j)));
    A1g = precips_data(p).A1g;
    Np = d.N_sites;
    if isempty(Np)
        Np = 1/d.Omega;
    end
    Ex = zeros(e.N_explicit + 1, 1);
    Ex(2:numel(d.E_extra)+1) = d.E_extra(:);
    lf = @(N) log(Np) - (N*precips_data(p).g_unit + A1g*N.^(2/3) - N*mu_u)/kT;
    zp = zeros(e.nz, 1);
    for k = 1:e.ncell
        a = e.cell_a(k);
        b = e.cell_b(k);
        if b - a + 1 <= 400
            Nn = (a:b)';
            lw = zeros(numel(Nn), 1);
        else
            Nn = linspace(a, b, 2001)';
            lw = log((b - a + 1)/2001)*ones(numel(Nn), 1);
        end
        lv = lf(Nn) + lw;
        if b <= e.N_explicit
            lv = lv - Ex(a)/kT;
        end
        lmax = max(lv);
        lC = lmax + log(sum(exp(lv - lmax)));
        zp(k) = exp(max(lC, log(1e-250)));
    end
    z(e.off + (1:e.nz)') = zp;
end
end
