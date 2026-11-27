function sp = kinetic_species(defects, conditions, T, useAll)
% Builds the species list of the D3RP model at temperature T (K):
% band electrons and holes, self-trapped holes and every chargestate of the
% simulated defects, with their thermodynamic and transport properties.
% Only quantities derived at T are returned; inputs (T, constants, flags)
% are not copied - they are read from conditions where needed.
%
%   eta_i = g_i(T) + kBT*[ln(c_i/N_i) + delta_i] + q_i*psi
%   carrier k (core/carrier_list.m, level E_k, prefactor N_k):
%          electron-like g = E_k, hole-like g = -E_k (delta_i = degeneracy
%          correction: Fermi-Dirac for band carriers, lattice gas for
%          localized carriers; core/carrier_degeneracy.m)
%   defect chargestate: g = cs_Eform - dG_vib(T)  (KROGER vib-entropy flag;
%          'Quantum' scaled by conditions.vibent_f_S),
%          N = cs_tot_prefactor, D = cs_Do*exp(-cs_Emigration/kBT)
%
% useAll = true ignores conditions.kinetic_defect_list and includes
% every defect of the database (used to evaluate reaction energies for
% the rxns database).
%
% Carrier species are the first K species, named by conditions.carrier_names;
% in the rxns database their index code is -k.
if nargin < 4
    useAll = false;
end
kB = conditions.kB;
kT = kB*T;
bands = kinetic_band_params(T, conditions);
nel = defects.num_elements;

%% selection of defects to simulate
hasList = isfield(conditions, 'kinetic_defect_list');
if hasList
    hasList = ~isempty(conditions.kinetic_defect_list);
end
if useAll
    hasList = false;
end
if hasList
    dsel = zeros(1, numel(conditions.kinetic_defect_list));
    for k = 1:numel(conditions.kinetic_defect_list)
        kk = find(strcmp(defects.defect_names, conditions.kinetic_defect_list{k}));
        notFound = isempty(kk);
        if notFound
            error('kinetic_species: defect %s is not in the database', conditions.kinetic_defect_list{k})
        end
        dsel(k) = kk(1);
    end
else
    dsel = 1:defects.num_defects;
end

%% vibrational entropy term (same options as KROGER)
isQ = strcmp(conditions.vib_ent_flag, 'Quantum');
is3 = strcmp(conditions.vib_ent_flag, '3kB');
if isQ
    n_ph = 1/(exp(conditions.vibent_T0/T) - 1);
    f_vib = (1 + n_ph)*log(1 + n_ph) - n_ph*log(n_ph) + log(2);
    f_S = 1;                       % fraction of the quantum term (conditions.vibent_f_S, default 1)
    hasFS = isfield(conditions, 'vibent_f_S');
    if hasFS
        f_S = conditions.vibent_f_S;
    end
    dGvib_per_atom = f_S*3*kT*f_vib;
elseif is3
    dGvib_per_atom = 3*kT;
else
    dGvib_per_atom = 0;
end

%% electronic carriers (shared KROGER description: core/carrier_list.m)
% band carriers and localized (self-trapped) carriers, in the order of
% conditions.carrier_names; species index k = carrier k
cl = carrier_list(bands.Ec, bands.Ev, bands.Nc, bands.Nv, conditions);
K = cl.K;
names = cl.names;
code = -(1:K)';
q = cl.q;
g = -q.*cl.E;
lnN = log(cl.N);
dm = zeros(K, nel);
fam = zeros(K, 1);
carrier = (1:K)';
vth = NaN(K, 1);
D = zeros(K, 1);
mth = local_vec(conditions, 'carrier_mstar_th', K, NaN);
mu300 = local_vec(conditions, 'carrier_mu300', K, NaN);
muTexp = local_vec(conditions, 'carrier_mu_Texp', K, 0);
hopD0 = local_vec(conditions, 'carrier_hop_D0', K, 0);
hopEm = local_vec(conditions, 'carrier_hop_Em', K, 0);
kB_J = conditions.kB*conditions.q;
for k = 1:K
    if cl.is_band(k)
        badBand = ~(mth(k) > 0) || ~(mu300(k) > 0);
        if badBand
            error('kinetic_species: band carrier %s needs carrier_mstar_th and carrier_mu300', names{k})
        end
        vth(k) = 100*sqrt(3*kB_J*T/(mth(k)*conditions.mo));
        D(k) = mu300(k)*(T/300)^muTexp(k)*kT;
    else
        D(k) = hopD0(k)*exp(-hopEm(k)/kT);
    end
end
fam_names = {};
fam_members = {};
fam_dbindex = [];
ie = find(cl.is_band & cl.is_electron, 1);
ih = find(cl.is_band & ~cl.is_electron, 1);
noPrimary = isempty(ie) || isempty(ih);
if noPrimary
    error('kinetic_species: the carrier list needs at least one band electron and one band hole')
end

%% defect chargestates
cs_map = zeros(defects.num_cs, 1);
def_map = zeros(defects.num_defects, 1);
for kd = 1:numel(dsel)
    d = dsel(kd);
    fam_names{end+1} = defects.defect_names{d};
    fam_dbindex(end+1) = d;
    f = numel(fam_names);
    def_map(d) = f;
    idx = defects.cs_indices_lo(d):defects.cs_indices_hi(d);
    mem = zeros(1, numel(idx));
    for m = 1:numel(idx)
        k = idx(m);
        names{end+1, 1} = defects.cs_names{k};
        code(end+1, 1) = k;
        q(end+1, 1) = defects.cs_q(k);
        g(end+1, 1) = defects.cs_Eform(k) - dGvib_per_atom*sum(defects.cs_dm(k, :));
        lnN(end+1, 1) = log(defects.cs_tot_prefactor(k));
        D(end+1, 1) = defects.cs_Do(k)*exp(-defects.cs_Emigration(k)/kT);
        dm(end+1, :) = defects.cs_dm(k, :);
        fam(end+1, 1) = f;
        carrier(end+1, 1) = 0;
        cs_map(k) = numel(q);
        mem(m) = numel(q);
    end
    fam_members{f} = mem;
end

%% pack: derived quantities only (inputs stay in defects and conditions)
sp = struct();
sp.bands = bands;
sp.names = names;
sp.code = code;
sp.q = q;
sp.g = g;
sp.lnN = lnN;
sp.D = D;
sp.dm = dm;
sp.fam = fam;
sp.carrier = carrier;
sp.vth = [vth; NaN(numel(q) - K, 1)];
sp.ncar = K;
sp.icar = (1:K)';
sp.car_is_band = cl.is_band;
sp.car_is_electron = cl.is_electron;
sp.car_degen = cl.degen;
sp.car_E = cl.E;
sp.car_sgn = cl.sgn;
sp.fam_names = fam_names;
sp.fam_members = fam_members;
sp.fam_dbindex = fam_dbindex;
sp.cs_map = cs_map;
sp.def_map = def_map;
sp.dsel = dsel;
sp.Ns = numel(q);
sp.ie = ie;
sp.ih = ih;
end


function v = local_vec(s, f, K, dflt)
v = dflt*ones(K, 1);
hasIt = isfield(s, f);
if hasIt
    v = double(s.(f)(:));
    bad = numel(v) ~= K;
    if bad
        error('kinetic_species: %s must have one entry per carrier', f)
    end
    v(isnan(v)) = dflt;
end
end
