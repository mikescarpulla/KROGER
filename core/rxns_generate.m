function rl = rxns_generate(defects, conditions, gen)
% Generates the standard D3RP reaction network for every defect in
% the database, as a reaction list (rxns_new format).  The list
% is written to the rxns database by D3RP_Build_Ga2O3_Reactions.m,
% where it can be curated before it is used by the simulation.
%
% Reactions generated (mass action; kb by detailed balance unless noted),
% for every electronic carrier of conditions.carrier_names (band electrons
% e_k, band holes h_k, localized/self-trapped electrons STE_k and holes STH_k):
%   SRH_e              X^q + e_k  <-> X^(q-1)        kf = sigma_n*vth(e_k)
%   SRH_h              X^(q-1) + h_k <-> X^q         kf = sigma_p*vth(h_k)
%   band_to_band       e_k + h_m <-> 0               kf = B_rad
%   interband          c_1 <-> c_k (same sign band carriers, e.g. CB valleys,
%                      heavy/light holes)            kf = interband_k0
%   self_trapping      h_m <-> STH_k, e_m <-> STE_k  kf = polaron_nu0*exp(-polaron_E_trap(k)/kBT)
%   polaron_recombination  STH_k + e_m <-> 0, STE_k + h_m <-> 0
%                                                    kf = polaron_sigma(k)*vth(band carrier)
%   relaxation         parent^q <-> split^q          kf = nu0*exp(-relax_Ea/kBT)
%   complex            A^qa + B^qb <-> AB^(qa+qb)    diffusion limited
%   frenkel            V^q + I^q' <-> (q+q') h+ (or e-)   diffusion limited
%                      (first band hole / electron of the carrier list)
%
% gen: generation parameters (used only here; the values end up in rxns,
% which is then the only place they are stored)
%   nu0_attempt     attempt frequency (s^-1) for relaxation and 'Eb_attempt'
%   r_capture_cm    capture radius of diffusion-limited reactions (cm)
%   coulomb_flag    1/0, Debye-Smoluchowski factor for charged pairs
%   complex_dissociation_flag  'DetailedBalance' or 'Eb_attempt'
%   frenkel_flag    'On'/'Off'
%   B_rad           band-to-band coefficient (cm3/s)
%   interband_k0    rate constant of interband/intervalley transfer (s^-1)
%   relax_Ea        barrier of unrelaxed V_Ga -> split configuration (eV)
%   polaron_nu0     self-trapping attempt frequency (s^-1)
%   polaron_E_trap  1 x K self-trapping barrier of each localized carrier
%                   (eV; entries of band carriers are ignored)
%   polaron_sigma   1 x K capture cross section of each localized carrier
%                   for band carriers of opposite sign (cm2)
% K and the order are those of conditions.carrier_names.  SRH cross
% sections follow the charge rule of rxns_default_sigma.
% conditions is used only for the species list.
sp = kinetic_species(defects, conditions, conditions.T_anneal, true);
names = sp.names;
q = sp.q;
D = sp.D;
dm = sp.dm;
ie = sp.ie;
ih = sp.ih;
K = sp.ncar;
bandE = find(sp.car_is_band & sp.car_is_electron);
bandH = find(sp.car_is_band & ~sp.car_is_electron);
locE = find(~sp.car_is_band & sp.car_is_electron);
locH = find(~sp.car_is_band & ~sp.car_is_electron);
tag = names(1:K);
tag{ie} = 'e';
tag{ih} = 'h';
badGen = (numel(gen.polaron_E_trap) ~= K) || (numel(gen.polaron_sigma) ~= K);
if badGen
    error('rxns_generate: gen.polaron_E_trap and gen.polaron_sigma need one entry per carrier (%d)', K)
end
rl = rxns_new();
nfam = numel(sp.fam_names);
isEbAttempt = strcmp(gen.complex_dissociation_flag, 'Eb_attempt');
kbCx = 'DetailedBalance';
if isEbAttempt
    kbCx = 'Eb_attempt';
end

%% SRH capture and emission between adjacent chargestates, every band carrier
for f = 1:nfam
    mem = sp.fam_members{f};
    [~, srt] = sort(q(mem), 'descend');
    mem = mem(srt);
    for m = 1:numel(mem)-1
        ia = mem(m);
        ib = mem(m+1);
        isAdj = (q(ia) - q(ib)) == 1;
        if ~isAdj
            warning('rxns_generate: chargestates %s and %s are not adjacent (negative-U center?) - no SRH link created; insert the intermediate with defects_db_insert_intermediates', names{ia}, names{ib})
            continue
        end
        [sn, ~] = rxns_default_sigma(q(ia));
        [~, sh] = rxns_default_sigma(q(ib));
        for ke = bandE(:)'
            hasN = sn > 0;
            if hasN
                par = struct('sigma', sn);
                rl = rxns_add(rl, {names{ia}, names{ke}}, {names{ib}}, 'SRH', par, sprintf('SRH %s: %s + %s -> %s', tag{ke}, names{ia}, tag{ke}, names{ib}), 'SRH_e');
            end
        end
        for kh = bandH(:)'
            hasP = sh > 0;
            if hasP
                par = struct('sigma', sh);
                rl = rxns_add(rl, {names{ib}, names{kh}}, {names{ia}}, 'SRH', par, sprintf('SRH %s: %s + %s -> %s', tag{kh}, names{ib}, tag{kh}, names{ia}), 'SRH_h');
            end
        end
    end
end

%% band to band (every band electron with every band hole)
hasB = gen.B_rad > 0;
if hasB
    for ke = bandE(:)'
        for kh = bandH(:)'
            par = struct('k0', gen.B_rad);
            rl = rxns_add(rl, {names{ke}, names{kh}}, {}, 'arrhenius', par, sprintf('band-to-band: %s + %s -> 0', tag{ke}, tag{kh}), 'band_to_band');
        end
    end
end

%% interband / intervalley transfer (keeps the bands of one sign in equilibrium)
groups = {bandE, bandH};
for gI = 1:2
    grp = groups{gI};
    for m = 2:numel(grp)
        par = struct('k0', gen.interband_k0);
        rl = rxns_add(rl, {names{grp(1)}}, {names{grp(m)}}, 'arrhenius', par, sprintf('interband: %s -> %s', names{grp(1)}, names{grp(m)}), 'interband');
    end
end

%% self-trapping and polaron recombination
locAll = [locH(:); locE(:)];
for kl = locAll(:)'
    isHole = ~sp.car_is_electron(kl);
    if isHole
        same = bandH;
        opp = bandE;
    else
        same = bandE;
        opp = bandH;
    end
    for kb = same(:)'
        par = struct('k0', gen.polaron_nu0, 'E_activation', gen.polaron_E_trap(kl));
        rl = rxns_add(rl, {names{kb}}, {names{kl}}, 'arrhenius', par, sprintf('self-trapping: %s -> %s', tag{kb}, names{kl}), 'self_trapping');
    end
    for ko = opp(:)'
        par = struct('sigma', gen.polaron_sigma(kl));
        rl = rxns_add(rl, {names{kl}, names{ko}}, {}, 'SRH', par, sprintf('polaron recombination: %s + %s -> 0', names{kl}, tag{ko}), 'polaron_recombination');
    end
end

%% relaxation of unrelaxed V_Ga into split configurations
for kd = 1:numel(sp.dsel)
    d = sp.dsel(kd);
    pname = defects.defect_relax_parent{d};
    hasParent = ~isempty(pname);
    if ~hasParent
        continue
    end
    dp = find(strcmp(defects.defect_names, pname));
    parentMissing = isempty(dp);
    if parentMissing
        warning('rxns_generate: relaxation parent %s of %s not in the database', pname, defects.defect_names{d})
        continue
    end
    memR = sp.fam_members{sp.def_map(d)};
    memP = sp.fam_members{sp.def_map(dp(1))};
    par = struct('k0', gen.nu0_attempt, 'E_activation', gen.relax_Ea);
    for m = 1:numel(memR)
        ir = memR(m);
        ip = memP(q(memP) == q(ir));
        hasMatch = ~isempty(ip);
        if hasMatch
            rl = rxns_add(rl, {names{ip(1)}}, {names{ir}}, 'arrhenius', par, sprintf('relaxation: %s -> %s', names{ip(1)}, names{ir}), 'relaxation');
        end
    end
end

%% complex formation from constituents
for kd = 1:numel(sp.dsel)
    d = sp.dsel(kd);
    isCx = defects.defect_is_complex(d);
    if ~isCx
        continue
    end
    nA = defects.defect_constituents{d, 1};
    nB = defects.defect_constituents{d, 2};
    dA = find(strcmp(defects.defect_names, nA));
    dB = find(strcmp(defects.defect_names, nB));
    missing = isempty(dA) || isempty(dB);
    if missing
        warning('rxns_generate: constituents of %s not in the database - complex formed by no reaction', defects.defect_names{d})
        continue
    end
    memC = sp.fam_members{sp.def_map(d)};
    memA = sp.fam_members{sp.def_map(dA(1))};
    memB = sp.fam_members{sp.def_map(dB(1))};
    for m = 1:numel(memC)
        iC = memC(m);
        for a = 1:numel(memA)
            iA = memA(a);
            for b = 1:numel(memB)
                iB = memB(b);
                qOK = (q(iA) + q(iB)) == q(iC);
                if ~qOK
                    continue
                end
                isImmobile = (D(iA) + D(iB)) <= 0;
                if isImmobile
                    continue
                end
                par = struct('capture_radius', gen.r_capture_cm, 'coulomb_flag', gen.coulomb_flag, 'kb_mode', kbCx, 'kb_k0', gen.nu0_attempt);
                rl = rxns_add(rl, {names{iA}, names{iB}}, {names{iC}}, 'diffusion', par, sprintf('complex: %s + %s -> %s', names{iA}, names{iB}, names{iC}), 'complex');
            end
        end
    end
end

%% Frenkel pair annihilation / generation
useFrenkel = strcmp(gen.frenkel_flag, 'On');
if useFrenkel
    vacF = zeros(1, 0);
    intF = zeros(1, 0);
    vacEl = zeros(1, 0);
    intEl = zeros(1, 0);
    for f = 1:nfam
        d = sp.fam_dbindex(f);
        isCx = defects.defect_is_complex(d);
        if isCx
            continue
        end
        row = dm(sp.fam_members{f}(1), :);
        nz = find(row ~= 0);
        isSingle = numel(nz) == 1;
        if ~isSingle
            continue
        end
        isVac = row(nz) == -1;
        isInt = row(nz) == 1;
        if isVac
            vacF(end+1) = f;
            vacEl(end+1) = nz;
        elseif isInt
            intF(end+1) = f;
            intEl(end+1) = nz;
        end
    end
    for a = 1:numel(vacF)
        for b = 1:numel(intF)
            sameEl = vacEl(a) == intEl(b);
            if ~sameEl
                continue
            end
            memV = sp.fam_members{vacF(a)};
            memI = sp.fam_members{intF(b)};
            for mv = 1:numel(memV)
                for mi = 1:numel(memI)
                    iV = memV(mv);
                    iI = memI(mi);
                    isImmobile = (D(iV) + D(iI)) <= 0;
                    if isImmobile
                        continue
                    end
                    Qs = q(iV) + q(iI);
                    if Qs > 0
                        prods = repmat(names(ih), 1, Qs);
                    elseif Qs < 0
                        prods = repmat(names(ie), 1, -Qs);
                    else
                        prods = {};
                    end
                    par = struct('capture_radius', gen.r_capture_cm, 'coulomb_flag', gen.coulomb_flag);
                    rl = rxns_add(rl, {names{iV}, names{iI}}, prods, 'diffusion', par, sprintf('Frenkel: %s + %s -> 0', names{iV}, names{iI}), 'frenkel');
                end
            end
        end
    end
end
end
