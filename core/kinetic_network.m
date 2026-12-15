function model = kinetic_network(defects, conditions, T, rxns)
% Builds the species list and the reaction network (with rate constants) at
% temperature T (K), for the 1D model (KROGER.D3RP1D) and the 0D kinetic SQ
% (KROGER.DK).  kinetic_network_at_T re-evaluates it at another T.  The model holds
% only quantities derived at T; T itself and all inputs stay in conditions,
% defects and rxns (the caller passes the same T it built the model with).
%
% Species and their electrochemical potentials: see kinetic_species.
%   eta_i = g_i(T) + kBT*[ln(c_i/N_i) + delta_i] + q_i*psi
% In equilibrium with reservoirs eta_i = sum_k dm_ik*mu_k - q_i*EF, which
% reproduces KROGER's dG = Eform + q*EF - dm*mu - dG_vib.
%
% Reactions come ONLY from the rxns database (rxns_load), which
% is the master list of the network.  Reactions with open_rxns = false or
% frozen_rxns = true are left out; reactions with a species that is not
% simulated (defect not in conditions.kinetic_defect_list, STH switched
% off) are left out with a warning; reactions frozen by
% conditions.frozen_processes (their kind, kinetic_reaction_kind.m, or their
% name; kinetic_frozen_processes.m) are left out and counted in
% model.rxn_counts.frozen_by_process.  rx.kind holds each kept reaction's kind.
%
% Mass action: rate = kf*prod(c_reac.^nu) - kb*prod(c_prod.^nu), with
%   'diffusion' : kf = 4*pi*rc*(DA+DB)*fCoulomb*exp(-Ea/kBT)
%   'arrhenius' : kf = k0*exp(-Ea/kBT)
%   'SRH'       : kf = sigma*vth*exp(-Ea/kBT)  (vth of the band-carrier reactant)
% and kb by kb_mode:
%   'DetailedBalance' : kb = kf*prod(N_reac)/prod(N_prod)*exp((sum g_prod - sum g_reac)/kBT)
%   'Eb_attempt'      : kb = kb_k0*exp(-Eb/kBT), Eb = sum g_reac - sum g_prod (not detailed balanced)
%   'delta_G'         : as DetailedBalance but with the stored rxns.delta_G
% For degenerate carriers each direction is reduced by exp(-delta) for every
% electronic carrier it produces (Pauli blocking for band carriers, site
% exclusion for localized carriers), which keeps detailed balance exact.
%
% Mediated diffusion (conditions.mediated_diffusion_flag = 'On'): a
% chargestate with a mediator (defects.cs_diffusion_mediator_name) diffuses with
%   D_eff = D(T)*a_med,  a_med = sum_m c_m/N_m   ('site_fraction', default)
%                        a_med = sum_m c_m       ('concentration', as in the
%                                                 KROGER SQ draft)
% where m runs over the mediator chargestate (or all chargestates of a
% mediator defect).  'diffusion' reactions of a mediated species use D_eff.
kT = conditions.kB*T;
sp = kinetic_species(defects, conditions, T);
bands = sp.bands;
names = sp.names;
q = sp.q;
g = sp.g;
lnN = sp.lnN;
D = sp.D;
dm = sp.dm;
Ns = sp.Ns;
icar = sp.icar;
K = sp.ncar;
e2_4pieps0 = 1.439964548e-7;    % e^2/(4 pi eps0) in eV*cm

%% mediated diffusion
med = local_mediators(defects, conditions, sp);

%% reactions from the rxns database
rx = struct();
rx.reac = {};
rx.prod = {};
rx.lkf = [];
rx.lkb_override = [];
rx.dG_override = [];
rx.src = [];
rx.label = {};
rx.category = {};
rx.kind = {};
rx.diffpair = zeros(0, 2);
% rate-law parameters of each used reaction (for kinetic_network_at_T):
% rcode 1 diffusion, 2 arrhenius, 3 SRH; k0 = k0 or sigma; jb = band carrier
% of an SRH reaction; kbcode 0 DetailedBalance, 1 Eb_attempt, 2 delta_G
rx.rcode = zeros(0, 1);
rx.rc = zeros(0, 1);
rx.coul = zeros(0, 1);
rx.Ea = zeros(0, 1);
rx.k0 = zeros(0, 1);
rx.jb = zeros(0, 1);
rx.kbcode = zeros(0, 1);
rx.kb_k0 = zeros(0, 1);
nClosed = 0;
nFrozen = 0;
nZero = 0;
nFrozenByProcess = 0;
dropped = {};
frozenProcesses = kinetic_frozen_processes(conditions);
for k = 1:numel(frozenProcesses.reactions)
    isKnown = any(strcmp(rxns.rxn_names, frozenProcesses.reactions{k}));
    if ~isKnown
        error('conditions.frozen_processes.reactions: %s is not a reaction of the rxns database', frozenProcesses.reactions{k})
    end
end
for r = 1:rxns.num_rxns
    isClosed = ~rxns.open_rxns(r);
    if isClosed
        nClosed = nClosed + 1;
        continue
    end
    isFrozen = rxns.frozen_rxns(r);
    if isFrozen
        nFrozen = nFrozen + 1;
        continue
    end
    [ir, okR] = local_resolve(rxns.reactant_names(r, :), rxns.r_stoich(r, :), names);
    [ip, okP] = local_resolve(rxns.product_names(r, :), rxns.p_stoich(r, :), names);
    isMissing = ~(okR && okP);
    if isMissing
        dropped{end+1} = rxns.rxn_names{r};
        continue
    end
    kind = kinetic_reaction_kind(ir, ip, sp);
    isFrozenKind = any(strcmp(kind, frozenProcesses.reaction_kinds));
    isFrozenName = any(strcmp(rxns.rxn_names{r}, frozenProcesses.reactions));
    if isFrozenKind || isFrozenName
        nFrozenByProcess = nFrozenByProcess + 1;
        continue
    end
    Ea = rxns.E_activation(r);
    if isnan(Ea)
        Ea = 0;
    end
    rt = rxns.rate_type{r};
    pair = [0 0];
    rcode = 0;
    rcv = NaN;
    coulv = 0;
    k0v = NaN;
    jbv = 0;
    isDiff = strcmp(rt, 'diffusion');
    isArr = strcmp(rt, 'arrhenius');
    isSRH = strcmp(rt, 'SRH');
    if isDiff
        isTwo = numel(ir) == 2;
        if ~isTwo
            error('kinetic_network: diffusion-limited reaction %d (%s) must have exactly two reactants', r, rxns.rxn_names{r})
        end
        rc = rxns.capture_radius(r);
        noRc = ~(rc > 0);
        if noRc
            error('kinetic_network: reaction %d (%s) needs a capture_radius', r, rxns.rxn_names{r})
        end
        Dsum = diffusion_capture_coefficient(sp.D_axes(ir(1), :) + sp.D_axes(ir(2), :));
        isImmobile = Dsum <= 0;
        if isImmobile
            nZero = nZero + 1;
            continue
        end
        useCoul = rxns.coulomb_flag(r) ~= 0;
        fC = local_coulomb(q(ir(1)), q(ir(2)), e2_4pieps0, conditions.eps_r, kT, rc, useCoul);
        lk = log(4*pi*rc*Dsum*fC) - Ea/kT;
        pair = ir(:)';
        rcode = 1;
        rcv = rc;
        coulv = double(useCoul);
    elseif isArr
        k0 = rxns.k0(r);
        isZero = ~(k0 > 0);
        if isZero
            nZero = nZero + 1;
            continue
        end
        lk = log(k0) - Ea/kT;
        rcode = 2;
        k0v = k0;
    elseif isSRH
        isBandReac = ~isnan(sp.vth(ir));
        hasBand = any(isBandReac);
        if ~hasBand
            error('kinetic_network: SRH reaction %d (%s) has no band-carrier reactant', r, rxns.rxn_names{r})
        end
        jb = ir(find(isBandReac, 1));
        vth = sp.vth(jb);
        sg = rxns.sigma(r);
        isZero = ~(sg > 0);
        if isZero
            nZero = nZero + 1;
            continue
        end
        lk = log(sg*vth) - Ea/kT;
        rcode = 3;
        k0v = sg;
        jbv = jb;
    end
    rx.reac{end+1} = ir;
    rx.prod{end+1} = ip;
    rx.lkf(end+1) = lk;
    rx.src(end+1) = r;
    rx.label{end+1} = rxns.rxn_names{r};
    rx.category{end+1} = rxns.rxn_category{r};
    rx.kind{end+1} = kind;
    rx.diffpair(end+1, :) = pair;
    rx.rcode(end+1, 1) = rcode;
    rx.rc(end+1, 1) = rcv;
    rx.coul(end+1, 1) = coulv;
    rx.Ea(end+1, 1) = Ea;
    rx.k0(end+1, 1) = k0v;
    rx.jb(end+1, 1) = jbv;
    lko = NaN;
    dGo = NaN;
    isEb = strcmp(rxns.kb_mode{r}, 'Eb_attempt');
    isDG = strcmp(rxns.kb_mode{r}, 'delta_G');
    if isEb
        Eb = sum(g(ir)) - sum(g(ip));
        lko = log(rxns.kb_k0(r)) - Eb/kT;
    elseif isDG
        dGo = rxns.delta_G(r);
        if isnan(dGo)
            error('kinetic_network: reaction %d (%s) has kb_mode delta_G but no delta_G', r, rxns.rxn_names{r})
        end
    end
    rx.lkb_override(end+1) = lko;
    kbc = 0;
    kbk0 = NaN;
    if isEb
        kbc = 1;
        kbk0 = rxns.kb_k0(r);
    elseif isDG
        kbc = 2;
    end
    rx.kbcode(end+1, 1) = kbc;
    rx.kb_k0(end+1, 1) = kbk0;
    rx.dG_override(end+1) = dGo;
end
hasDropped = ~isempty(dropped);
if hasDropped
    nShow = min(5, numel(dropped));
    warning('kinetic_network: %d reactions involve species that are not simulated and were left out, e.g. %s', numel(dropped), strjoin(dropped(1:nShow), '; '))
end

%% matrices, detailed balance, Jacobian triplets
R = numel(rx.lkf);
rr = [];
cc = [];
for r = 1:R
    rr = [rr r*ones(1, numel(rx.reac{r}))];
    cc = [cc rx.reac{r}(:)'];
end
Mf = sparse(rr, cc, 1, R, Ns);
rr = [];
cc = [];
for r = 1:R
    rr = [rr r*ones(1, numel(rx.prod{r}))];
    cc = [cc rx.prod{r}(:)'];
end
Mb = sparse(rr, cc, 1, R, Ns);
S = (Mb - Mf)';
rx.Mf = Mf;
rx.Mb = Mb;
rx.S = S;
rx.Sabs = abs(S);
rx.lkf = rx.lkf(:);
dG = Mb*g - Mf*g;
useDG = ~isnan(rx.dG_override(:));
dG(useDG) = rx.dG_override(useDG);
rx.lkb = rx.lkf + Mf*lnN - Mb*lnN + dG/kT;
ovr = ~isnan(rx.lkb_override(:));
rx.lkb(ovr) = rx.lkb_override(ovr);
% stoichiometry of the electronic carriers (R x K): each direction is
% reduced by exp(-delta) for every carrier it produces (Pauli blocking /
% site exclusion), which keeps detailed balance exact
rx.Cf = full(Mf(:, icar));
rx.Cb = full(Mb(:, icar));

chargeErr = abs(S'*q);
badQ = find(chargeErr > 1e-12, 1);
hasBadQ = ~isempty(badQ);
if hasBadQ
    error('kinetic_network: reaction %s does not conserve charge', rx.label{badQ})
end
elemErr = max(abs(S'*dm), [], 2);
badM = find(elemErr > 1e-12, 1);
hasBadM = ~isempty(badM);
if hasBadM
    error('kinetic_network: reaction %s does not conserve atoms', rx.label{badM})
end

ti = [];
tk = [];
tr = [];
tc = [];
tw = [];
tm = [];
for r = 1:R
    [si, ~, sv] = find(S(:, r));
    [~, kf_, cf_] = find(Mf(r, :));
    [~, kb_, cb_] = find(Mb(r, :));
    for a = 1:numel(si)
        nf = numel(kf_);
        ti = [ti si(a)*ones(1, nf)];
        tk = [tk kf_(:)'];
        tr = [tr r*ones(1, nf)];
        tc = [tc sv(a)*cf_(:)'];
        tw = [tw ones(1, nf)];
        tm = [tm zeros(1, nf)];
        nb = numel(kb_);
        ti = [ti si(a)*ones(1, nb)];
        tk = [tk kb_(:)'];
        tr = [tr r*ones(1, nb)];
        tc = [tc -sv(a)*cb_(:)'];
        tw = [tw 2*ones(1, nb)];
        tm = [tm zeros(1, nb)];
        for kc = 1:K
            hasCb = rx.Cb(r, kc) ~= 0;
            if hasCb
                ti = [ti si(a)];
                tk = [tk icar(kc)];
                tr = [tr r];
                tc = [tc -sv(a)*rx.Cb(r, kc)];
                tw = [tw 1];
                tm = [tm kc];
            end
            hasCf = rx.Cf(r, kc) ~= 0;
            if hasCf
                ti = [ti si(a)];
                tk = [tk icar(kc)];
                tr = [tr r];
                tc = [tc sv(a)*rx.Cf(r, kc)];
                tw = [tw 2];
                tm = [tm kc];
            end
        end
    end
end
rx.tri.i = ti(:);
rx.tri.k = tk(:);
rx.tri.r = tr(:);
rx.tri.coef = tc(:);
rx.tri.which = tw(:);
rx.tri.mult = tm(:);
rx.tri.rowE = tr(:) + (tw(:) - 1)*R;

%% diffusion-limited reactions of mediated species: kf and kb scale with
%% s_r = (DA*aA + DB*aB)/(DA + DB), aX = mediator activity (1 if unmediated)
rx = kinetic_mediated_reactions(rx, med, D, S, Ns);

%% pack the model: the species data of build_species plus the network
model = sp;
model.R = R;
model.rx = rx;
model.med = med;
model.rxn_counts = struct('used', R, 'closed', nClosed, 'frozen', nFrozen, 'zero_rate', nZero, 'not_simulated', numel(dropped), 'frozen_by_process', nFrozenByProcess);
end


function [idx, ok] = local_resolve(nm, st, names)
% species indices (repeated by stoichiometry) of one side of a reaction
idx = zeros(1, 0);
ok = true;
for k = 1:numel(nm)
    isEmpty = isempty(nm{k}) || st(k) == 0;
    if isEmpty
        continue
    end
    j = find(strcmp(names, nm{k}));
    notFound = isempty(j);
    if notFound
        ok = false;
        return
    end
    isInt = st(k) == round(st(k));
    if ~isInt
        error('kinetic_network: non-integer stoichiometry for %s', nm{k})
    end
    idx = [idx j(1)*ones(1, st(k))];
end
end


function med = local_mediators(defects, conditions, sp)
% mediated-diffusion data: species sp_i (n x 1) and weight matrix A (n x Ns),
% mediator activity a = A*c
med = struct();
med.n = 0;
med.sp = zeros(0, 1);
med.A = sparse(0, sp.Ns);
isOn = isfield(conditions, 'mediated_diffusion_flag');
if isOn
    isOn = strcmp(conditions.mediated_diffusion_flag, 'On');
end
if ~isOn
    return
end
useConc = false;
hasNorm = isfield(conditions, 'mediated_diffusion_norm');
if hasNorm
    useConc = strcmp(conditions.mediated_diffusion_norm, 'concentration');
end
ri = [];
ci = [];
vi = [];
for i = 1:sp.Ns
    k = sp.code(i);
    isDefect = k > 0;
    if ~isDefect
        continue
    end
    mname = defects.cs_diffusion_mediator_name{k};
    noMed = isempty(mname);
    if noMed
        continue
    end
    isImmobile = sp.D(i) <= 0;
    if isImmobile
        continue
    end
    mem = find(strcmp(sp.names, mname));
    noCs = isempty(mem);
    if noCs
        f = find(strcmp(sp.fam_names, mname));
        hasFam = ~isempty(f);
        if hasFam
            mem = sp.fam_members{f(1)};
        end
    end
    med.sp(end+1, 1) = i;
    n = numel(med.sp);
    noMem = isempty(mem);
    if noMem
        warning('kinetic_network: mediator %s of %s is not simulated - %s will not diffuse', mname, sp.names{i}, sp.names{i})
        continue
    end
    for m = 1:numel(mem)
        ri(end+1) = n;
        ci(end+1) = mem(m);
        if useConc
            vi(end+1) = 1;
        else
            vi(end+1) = exp(-sp.lnN(mem(m)));
        end
    end
end
med.n = numel(med.sp);
med.A = sparse(ri, ci, vi, med.n, sp.Ns);
[med.pk, med.pm, med.pw] = find(med.A);
med.pk = med.pk(:);
med.pm = med.pm(:);
med.pw = med.pw(:);
if med.n > 0
    fprintf('Mediated diffusion on for %d chargestates\n', med.n);
end
end


function fC = local_coulomb(qa, qb, e2, eps_r, kT, rc, useCoul)
% Debye-Smoluchowski factor for diffusion-limited reaction of charged species
% (unscreened): k = 4*pi*rc*(DA+DB)*delta/(exp(delta)-1), delta = qa*qb*e^2/(4*pi*eps*kT*rc)
if useCoul
    delta = qa*qb*e2/(eps_r*kT*rc);
    fC = kinetic_bernoulli(delta);
else
    fC = 1;
end
fC = max(fC, 1e-300);
end
