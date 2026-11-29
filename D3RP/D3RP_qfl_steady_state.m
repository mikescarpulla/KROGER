function qfl = D3RP_qfl_steady_state(conditions, defects, rxns)
% Steady state of defect chargestates and localized (self-trapped) carriers
% for specified quasi-Fermi levels of the band electrons and holes
% (illumination, injection, or any non-equilibrium carrier population).
%
% Problem (0D, temperature conditions.qfl_T):
%   - band carriers are fixed: every electron-like band carrier of the
%     carrier list follows EFn, every hole-like band carrier follows EFp
%     (Fermi-Dirac/hybrid statistics of core/carrier_concentrations.m)
%   - defect family totals are fixed (conditions.qfl_totals_mode:
%     'fullquench', 'equilibrium' or 'user', see D3RP_initial_bulk)
%   - chargestates and localized carriers follow from the steady state of
%     the "electronic" reactions of the rxns database: capture/emission
%     between chargestates of one defect (SRH, any number of band
%     carriers), self-trapping/detrapping and polaron recombination.  Rates
%     are mass action with detailed-balance reverse rates and Pauli/site
%     exclusion factors, exactly as in the KROGER.D3RP1D transport model.
%   - reactions that change the defect identity (complex formation,
%     Frenkel pairs, relaxation, ...) are frozen; reactions among band
%     carriers only (band-to-band, interband) do not change the unknowns
%     and are only used for the radiative recombination rate
% With EFn = EFp the result is the dark full-quench distribution at that EF
% (detailed balance).  Charge neutrality is NOT imposed: the quasi-Fermi
% levels are inputs and the net charge is reported.
%
% conditions fields:
%   qfl_T            temperature (K)
%   qfl_EF_ref       'band_edges' (default): qfl_EFn_below_Ec, qfl_EFp_above_Ev
%                    (eV, vectors of equal length, one entry per case)
%                    'absolute': qfl_EFn, qfl_EFp on the KROGER scale (eV)
%   qfl_totals_mode  'fullquench' (default), 'equilibrium' or 'user'
%   qfl_tol          Newton tolerance on the log-balance residual (default 1e-11)
%   qfl_debug        true prints the Newton iterations
%
% Returns qfl (results only):
%   EFn, EFp (1 x P), C (P x Ns), Cfam_target (nfam x 1)
%                   species and family order: kinetic_species(
%                   defects, conditions, conditions.qfl_T) (names, fam_names)
%   U_SRH (1 x P)   net recombination rate through defects and polarons
%                   (cm^-3 s^-1): net consumption of band carriers by the
%                   electronic reactions, counted with the minority-flux
%                   carrier; U_SRH_roundoff = its roundoff bound
%   U_rad (1 x P)   net band-electron consumption by band-only reactions
%   rate (P x nE)   net rate of each electronic reaction; rate_rxns_index
%                   gives its row in rxns (rxns.rxn_names(rate_rxns_index))
%   Q (1 x P)       net charge density (e cm^-3) of all species
%   iterations, residual (1 x P), n_frozen_reactions
T = conditions.qfl_T;
kT = conditions.kB*T;
model = kinetic_network(defects, conditions, T, rxns);
b = model.bands;
Ns = model.Ns;
icar = model.icar;
K = model.ncar;
isCar = model.carrier > 0;
isLoc = false(Ns, 1);
isLoc(icar(~model.car_is_band)) = true;
isBandSp = false(Ns, 1);
isBandSp(icar(model.car_is_band)) = true;

%% quasi-Fermi levels
refMode = 'band_edges';
hasRef = isfield(conditions, 'qfl_EF_ref');
if hasRef
    refMode = conditions.qfl_EF_ref;
end
isAbs = strcmp(refMode, 'absolute');
if isAbs
    EFn = conditions.qfl_EFn(:)';
    EFp = conditions.qfl_EFp(:)';
else
    EFn = b.Ec - conditions.qfl_EFn_below_Ec(:)';
    EFp = b.Ev + conditions.qfl_EFp_above_Ev(:)';
end
P = numel(EFn);
badP = numel(EFp) ~= P;
if badP
    error('D3RP_qfl_steady_state: EFn and EFp need the same number of entries')
end

%% defect family totals
totMode = 'fullquench';
hasTot = isfield(conditions, 'qfl_totals_mode');
if hasTot
    totMode = conditions.qfl_totals_mode;
end
[cb0, ~, ~] = D3RP_initial_bulk(model, conditions, defects, rxns, T, totMode);
nfam = numel(model.fam_names);
Cfam = zeros(nfam, 1);
for f = 1:nfam
    Cfam(f) = sum(cb0(model.fam_members{f}));
end

%% classify reactions
R = model.R;
rx = model.rx;
isElec = false(R, 1);
isBandOnly = false(R, 1);
for r = 1:R
    sr = rx.reac{r};
    sq = rx.prod{r};
    allSp = [sr(:); sq(:)];
    allBand = all(isBandSp(allSp));
    if allBand
        isBandOnly(r) = true;
        continue
    end
    ncr = sr(~isCar(sr));
    ncp = sq(~isCar(sq));
    noDefect = isempty(ncr) && isempty(ncp);
    if noDefect
        isElec(r) = true;
        continue
    end
    oneEach = (numel(ncr) == 1) && (numel(ncp) == 1);
    if oneEach
        sameFam = model.fam(ncr) == model.fam(ncp);
        isElec(r) = sameFam;
    end
end
iE = find(isElec);
iB = find(isBandOnly);
nFrozen = R - numel(iE) - numel(iB);

%% unknowns: chargestates of defects with nonzero total, and localized carriers
U = false(Ns, 1);
for f = 1:nfam
    hasDef = Cfam(f) > 0;
    if hasDef
        U(model.fam_members{f}) = true;
    end
end
U(isLoc) = true;
iU = find(U);
nU = numel(iU);
pos = zeros(Ns, 1);
pos(iU) = 1:nU;
famU = model.fam(iU);
SE = full(rx.S(iU, iE));
SEp = max(SE, 0);
SEm = max(-SE, 0);
MfE = full(rx.Mf(iE, iU));
MbE = full(rx.Mb(iE, iU));
MfAll = rx.Mf(iE, :);
MbAll = rx.Mb(iE, :);
CbE = rx.Cb(iE, :);
CfE = rx.Cf(iE, :);
lkf = rx.lkf(iE);
lkb = rx.lkb(iE);
% columns of U that are localized carriers, and their carrier index
locU = find(isLoc(iU));
locK = model.carrier(iU(locU));
bandE = icar(model.car_is_band & model.car_is_electron);
bandH = icar(model.car_is_band & ~model.car_is_electron);

tol = 1e-11;
hasTol = isfield(conditions, 'qfl_tol');
if hasTol
    tol = conditions.qfl_tol;
end

qfl = struct();
qfl.EFn = EFn;
qfl.EFp = EFp;
qfl.Cfam_target = Cfam;
qfl.C = zeros(P, Ns);
qfl.U_SRH = zeros(1, P);
qfl.U_SRH_roundoff = zeros(1, P);
qfl.U_rad = zeros(1, P);
qfl.rate = zeros(P, numel(iE));
qfl.rate_rxns_index = rx.src(iE);
qfl.Q = zeros(1, P);
qfl.iterations = zeros(1, P);
qfl.residual = zeros(1, P);
qfl.n_frozen_reactions = nFrozen;

for ip = 1:P
    %% fixed band carriers and initial guess
    [cn, cl] = carrier_concentrations(EFn(ip), kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
    cp = carrier_concentrations(EFp(ip), kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
    ccar = cp;
    ccar(cl.is_electron) = cn(cl.is_electron);
    c = zeros(Ns, 1);
    c(icar) = ccar;
    EFmid = 0.5*(EFn(ip) + EFp(ip));
    cq = kinetic_qe_concentrations(model, conditions, T, EFmid, Cfam);
    isDefU = U & ~isCar;
    c(isDefU) = cq(isDefU);
    w = log(max(c(iU), 1e-250));
    %% Newton iterations in w = ln c
    conv = false;
    for it = 1:200
        c(iU) = exp(w);
        lnc = log(max(c, 1e-300));
        x = lnc(icar) - model.lnN(icar);
        [del, ddel] = carrier_degeneracy(x, model.car_is_band, model.car_degen, conditions);
        lf = lkf + MfAll*lnc - CbE*del;
        lb = lkb + MbAll*lnc - CfE*del;
        Ef = exp(min(lf, 690));
        Eb = exp(min(lb, 690));
        % log balance of each unknown species: F = ln(inflow) - ln(outflow)
        % (nearly linear in w for capture/emission chains, so Newton
        % converges in a few steps even across hundreds of decades)
        inF = SEp*Ef + SEm*Eb + 1e-300;
        outF = SEm*Ef + SEp*Eb + 1e-300;
        F = log(inF) - log(outF);
        dlf = MfE;
        dlb = MbE;
        for m = 1:numel(locU)
            jU = locU(m);
            kc = locK(m);
            dlf(:, jU) = dlf(:, jU) - CbE(:, kc)*ddel(kc);
            dlb(:, jU) = dlb(:, jU) - CfE(:, kc)*ddel(kc);
        end
        dEf = Ef.*dlf;
        dEb = Eb.*dlb;
        Jm = (SEp*dEf + SEm*dEb)./inF - (SEm*dEf + SEp*dEb)./outF;
        % family normalization replaces the balance of its largest member:
        % F = ln(sum of members) - ln(total)
        for f = 1:nfam
            hasDef = Cfam(f) > 0;
            if ~hasDef
                continue
            end
            memU = find(famU == f);
            [~, kmax] = max(w(memU));
            row = memU(kmax);
            cm = c(iU(memU));
            F(row) = log(sum(cm)) - log(Cfam(f));
            Jm(row, :) = 0;
            Jm(row, memU) = cm'/sum(cm);
        end
        Fs = F;
        Js = Jm;
        res = max(abs(Fs));
        % column equilibration: concentrations span hundreds of decades
        colScale = 1./max(max(abs(Js), [], 1), 1e-300);
        dw = -(Js.*colScale)\Fs;
        dw = dw.*colScale';
        bad = any(~isfinite(dw));
        if bad
            break
        end
        dw = max(min(dw, 30), -30);
        isDbg = isfield(conditions, 'qfl_debug') && conditions.qfl_debug;
        if isDbg
            [~, kw] = max(abs(dw));
            fprintf('   it %3d res %.2e max|dw| %.2e (%s)\n', it, res, max(abs(dw)), model.names{iU(kw)});
        end
        w = w + dw;
        stepmax = max(abs(dw));
        isConv = (res < tol) || (stepmax < 1e-12);
        if isConv
            conv = true;
            break
        end
    end
    if ~conv
        warning('D3RP_qfl_steady_state: case %d (EFn = %.4f, EFp = %.4f eV) did not converge (scaled residual %.2e)', ip, EFn(ip), EFp(ip), res)
    end
    c(iU) = exp(w);
    lnc = log(max(c, 1e-300));
    x = lnc(icar) - model.lnN(icar);
    del = carrier_degeneracy(x, model.car_is_band, model.car_degen, conditions);
    rateE = exp(min(lkf + MfAll*lnc - CbE*del, 690)) - exp(min(lkb + MbAll*lnc - CfE*del, 690));
    rateB = exp(min(rx.lkf(iB) + rx.Mf(iB, :)*lnc - rx.Cb(iB, :)*del, 690)) - exp(min(rx.lkb(iB) + rx.Mb(iB, :)*lnc - rx.Cf(iB, :)*del, 690));
    qfl.C(ip, :) = c';
    qfl.rate(ip, :) = rateE';
    % net recombination through defects and polarons: counted with the band
    % carrier whose gross capture/emission flux is smaller (less roundoff);
    % electrons and holes give the same U in steady state
    grossE = exp(min(lkf + MfAll*lnc - CbE*del, 690)) + exp(min(lkb + MbAll*lnc - CfE*del, 690));
    Ue = -sum(full(rx.S(bandE, iE))*rateE);
    Uh = -sum(full(rx.S(bandH, iE))*rateE);
    errE = eps*sum(abs(full(rx.S(bandE, iE)))*grossE);
    errH = eps*sum(abs(full(rx.S(bandH, iE)))*grossE);
    useH = errH < errE;
    if useH
        qfl.U_SRH(ip) = Uh;
        qfl.U_SRH_roundoff(ip) = errH;
    else
        qfl.U_SRH(ip) = Ue;
        qfl.U_SRH_roundoff(ip) = errE;
    end
    qfl.U_rad(ip) = -sum(full(rx.S(bandE, iB))*rateB);
    qfl.Q(ip) = model.q'*c;
    qfl.iterations(ip) = it;
    qfl.residual(ip) = res;
end
end
