function [Fc, Fz, Jcc, Jcz, Jzc, Jzz, aux, Gc, Gz] = precips_rates(precips_cells, precips_data, model, lnc, delcar, ddelcar, z, kbb, needJac)
% Production rates from precipitate nucleation, growth and dissolution at
% one point (see precips_new for the model and precips_setup for the size cells).
%   lnc      : Ns x 1 log concentrations of the network species
%   delcar   : K x 1 degeneracy corrections of the carriers; a direction
%              that produces carriers is reduced by exp(-nu*delta)
%   ddelcar  : K x 1 d(delta)/d(ln c) of the carriers
%   z        : nz x 1 precipitate cell populations C_k of all types (> 0)
%   kbb      : total sink strength k (cm^-1) of the Brailsford-Bullough
%              factor (1 + rho*k) (precips_sink_strength)
% At every face between cells k and k+1 (spacing h), with per-step
% attachment A = sum over monomers of a_m and detachment B = sum of b_m,
%   a_m = phi_m*h(rho)  (capture of a growth monomer, or emission of a
%                        shrink monomer: both grow the precipitate)
%   b_m = (emission of a growth monomer, or capture of a shrink monomer)
% the up- and down-fluxes of monomer m are (precips_face_factors)
%   U_m = g1(s)*a_m*f_k,  D_m = g2(s)*b_m*f_k+1,  s = ln(B/A),  f = C/W
% and C_k loses, C_k+1 gains sum(U_m - D_m)/h precipitates per time.
% Returns dc/dt of the species (Fc) and dz/dt (Fz), the Jacobian blocks
% w.r.t. ln c (Jcc, Jzc) and w.r.t. z (Jcz, Jzz) if needJac, aux(p) with the
% net and gross face fluxes and the nucleation rate, and the gross
% turnover Gc, Gz (forward + backward) of every species and variable.
Ns = numel(lnc);
nz = numel(z);
Fc = zeros(Ns, 1);
Fz = zeros(nz, 1);
Gc = zeros(Ns, 1);
Gz = zeros(nz, 1);
aux = struct('J_net', {}, 'J_gross', {}, 'J_nucleation', {});
ci = [];
cj = [];
cv = [];
czi = [];
czj = [];
czv = [];
zci = [];
zcj = [];
zcv = [];
zzi = [];
zzj = [];
zzv = [];
for p = 1:numel(precips_cells)
    e = precips_cells(p);
    t = precips_data(p);
    iz = e.off + (1:e.nz)';
    zp = z(iz);
    nf = e.nf;
    kl = (1:nf)';
    ku = kl + 1;
    fl = zp(kl)./e.cell_W(kl);
    fu = zp(ku)./e.cell_W(ku);
    hh = e.face_h;
    %% per-monomer channel strengths at every face
    nm = numel(e.mono);
    am = zeros(nf, nm);
    bm = zeros(nf, nm);
    % dependencies of ln(phi) on ln c: index and coefficient, per channel
    depA = cell(nm, 1);
    depB = cell(nm, 1);
    sA = zeros(nm, 1);      % species change per A event (grows the precipitate)
    sB = zeros(nm, 1);      % species change per B event
    for m = 1:nm
        if ~isfinite(t.lA(m))
            continue
        end
        j = e.mono(m);
        nu = e.mono_nu(m);
        cr = e.mono_car(m);
        dl = 0;
        ddl = 0;
        lcc = 0;
        if nu > 0
            dl = delcar(cr);
            ddl = ddelcar(cr);
            lcc = lnc(cr);
        end
        phf = exp(min(t.lA(m) + lnc(j) - nu*dl, 690));
        phb = exp(min(t.lB(m) + nu*lcc, 690));
        hcap1 = t.face_h(:, 1, 1) + kbb*t.face_h(:, 1, 2);
        hem2 = t.face_h(:, 2, 1) + kbb*t.face_h(:, 2, 2);
        hcap3 = t.face_h(:, 3, 1) + kbb*t.face_h(:, 3, 2);
        hem4 = t.face_h(:, 4, 1) + kbb*t.face_h(:, 4, 2);
        dcap = [j 1];
        dem = zeros(0, 2);
        if nu > 0
            dcap = [dcap; cr -nu*ddl];
            dem = [cr nu];
        end
        if e.mono_sgn(m) > 0
            am(:, m) = phf*hcap1;
            bm(:, m) = phb*hem2;
            depA{m} = dcap;
            depB{m} = dem;
            sA(m) = -1;
            sB(m) = 1;
        else
            am(:, m) = phb*hem4;
            bm(:, m) = phf*hcap3;
            depA{m} = dem;
            depB{m} = dcap;
            sA(m) = 1;
            sB(m) = -1;
        end
    end
    A = sum(am, 2);
    B = sum(bm, 2);
    Ap = max(A, 1e-300);
    Bp = max(B, 1e-300);
    s = log(Bp) - log(Ap);
    [g1, g2, dl1, dl2] = precips_face_factors(s, hh);
    Um = (g1.*fl).*am;          % nf x nm, events per time
    Dm = (g2.*fu).*bm;
    U = sum(Um, 2);
    Dn = sum(Dm, 2);
    Jn = (U - Dn)./hh;          % precipitates per time across each face
    Fz(iz(kl)) = Fz(iz(kl)) - Jn;
    Fz(iz(ku)) = Fz(iz(ku)) + Jn;
    Gz(iz(kl)) = Gz(iz(kl)) + (U + Dn)./hh;
    Gz(iz(ku)) = Gz(iz(ku)) + (U + Dn)./hh;
    for m = 1:nm
        j = e.mono(m);
        SU = sum(Um(:, m));
        SD = sum(Dm(:, m));
        Fc(j) = Fc(j) + sA(m)*SU + sB(m)*SD;
        Gc(j) = Gc(j) + SU + SD;
        nu = e.mono_nu(m);
        if nu > 0
            cr = e.mono_car(m);
            Fc(cr) = Fc(cr) - nu*(sA(m)*SU + sB(m)*SD);
            Gc(cr) = Gc(cr) + nu*(SU + SD);
        end
    end
    aux(p).J_net = Jn;
    aux(p).J_gross = (U + Dn)./hh;
    aux(p).J_nucleation = 0;
    if needJac
        %% w.r.t. z: U_m ~ C_k, D_m ~ C_k+1 (A, B do not depend on z)
        dJ_dl = g1.*A./(e.cell_W(kl).*hh);
        dJ_du = -g2.*B./(e.cell_W(ku).*hh);
        zzi = [zzi; iz(kl); iz(kl); iz(ku); iz(ku)];
        zzj = [zzj; iz(kl); iz(ku); iz(kl); iz(ku)];
        zzv = [zzv; -dJ_dl; -dJ_du; dJ_dl; dJ_du];
        for m = 1:nm
            j = e.mono(m);
            dUl = g1.*am(:, m)./e.cell_W(kl);
            dDu = g2.*bm(:, m)./e.cell_W(ku);
            nu = e.mono_nu(m);
            cr = e.mono_car(m);
            rows = j;
            wts = 1;
            if nu > 0
                rows = [j; cr];
                wts = [1; -nu];
            end
            for q = 1:numel(rows)
                czi = [czi; rows(q)*ones(2*nf, 1)];
                czj = [czj; e.off + kl; e.off + ku];
                czv = [czv; wts(q)*sA(m)*dUl; wts(q)*sB(m)*dDu];
            end
        end
        %% w.r.t. ln c: through a_m, b_m and s = ln(B/A)
        xs = [];
        for m = 1:nm
            if ~isempty(depA{m})
                xs = [xs; depA{m}(:, 1)];
            end
            if ~isempty(depB{m})
                xs = [xs; depB{m}(:, 1)];
            end
        end
        xs = unique(xs);
        for xi = xs(:)'
            % d a_m / d ln c_x and d b_m / d ln c_x (nf x nm)
            dam = zeros(nf, nm);
            dbm = zeros(nf, nm);
            for m = 1:nm
                if ~isempty(depA{m})
                    cf = sum(depA{m}(depA{m}(:, 1) == xi, 2));
                    dam(:, m) = cf*am(:, m);
                end
                if ~isempty(depB{m})
                    cf = sum(depB{m}(depB{m}(:, 1) == xi, 2));
                    dbm(:, m) = cf*bm(:, m);
                end
            end
            dsx = sum(dbm, 2)./Bp - sum(dam, 2)./Ap;
            dUm = (g1.*fl).*(dam + am.*(dl1.*dsx));
            dDm = (g2.*fu).*(dbm + bm.*(dl2.*dsx));
            dJ = (sum(dUm, 2) - sum(dDm, 2))./hh;
            zci = [zci; iz(kl); iz(ku)];
            zcj = [zcj; xi*ones(2*nf, 1)];
            zcv = [zcv; -dJ; dJ];
            for m = 1:nm
                j = e.mono(m);
                v = sA(m)*sum(dUm(:, m)) + sB(m)*sum(dDm(:, m));
                ci = [ci; j];
                cj = [cj; xi];
                cv = [cv; v];
                nu = e.mono_nu(m);
                if nu > 0
                    ci = [ci; e.mono_car(m)];
                    cj = [cj; xi];
                    cv = [cv; -nu*v];
                end
            end
        end
    end
    %% nucleation X_a + X_b -> P_2 (+ carriers), into the first cell (N = 2)
    for x = 1:numel(e.pair_a)
        if ~isfinite(t.lK(x))
            continue
        end
        ja = e.mono(e.pair_a(x));
        jb = e.mono(e.pair_b(x));
        nu = e.pair_nu(x);
        cr = e.pair_car(x);
        dl = 0;
        ddl = 0;
        lcc = 0;
        if nu > 0
            dl = delcar(cr);
            ddl = ddelcar(cr);
            lcc = lnc(cr);
        end
        phf = exp(min(t.lK(x) + lnc(ja) + lnc(jb) - nu*dl, 690));
        phb = exp(min(t.lKb(x) + nu*lcc, 690));
        f2 = zp(1);
        jn = phf - phb*f2;
        gn = phf + phb*f2;
        aux(p).J_nucleation = aux(p).J_nucleation + jn;
        Fz(iz(1)) = Fz(iz(1)) + jn;
        Gz(iz(1)) = Gz(iz(1)) + gn;
        Fc(ja) = Fc(ja) - jn;
        Fc(jb) = Fc(jb) - jn;
        Gc(ja) = Gc(ja) + gn;
        Gc(jb) = Gc(jb) + gn;
        if nu > 0
            Fc(cr) = Fc(cr) + nu*jn;
            Gc(cr) = Gc(cr) + nu*gn;
        end
        if needJac
            djc = -nu*ddl*phf - nu*phb*f2;
            zci = [zci; iz(1); iz(1)];
            zcj = [zcj; ja; jb];
            zcv = [zcv; phf; phf];
            ci = [ci; ja; ja; jb; jb];
            cj = [cj; ja; jb; ja; jb];
            cv = [cv; -phf; -phf; -phf; -phf];
            czi = [czi; ja; jb];
            czj = [czj; iz(1); iz(1)];
            czv = [czv; phb; phb];
            zzi = [zzi; iz(1)];
            zzj = [zzj; iz(1)];
            zzv = [zzv; -phb];
            if nu > 0
                zci = [zci; iz(1)];
                zcj = [zcj; cr];
                zcv = [zcv; djc];
                ci = [ci; ja; jb; cr; cr; cr];
                cj = [cj; cr; cr; ja; jb; cr];
                cv = [cv; -djc; -djc; nu*phf; nu*phf; nu*djc];
                czi = [czi; cr];
                czj = [czj; iz(1)];
                czv = [czv; -nu*phb];
            end
        end
    end
end
Jcc = [];
Jcz = [];
Jzc = [];
Jzz = [];
if needJac
    Jcc = sparse(ci, cj, cv, Ns, Ns);
    Jcz = sparse(czi, czj, czv, Ns, nz);
    Jzc = sparse(zci, zcj, zcv, nz, Ns);
    Jzz = sparse(zzi, zzj, zzv, nz, nz);
end
end
