function sp = kinetic_species(defects, conditions, T, useAll)
% Builds the species list of the kinetic models at temperature T (K):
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
%   defect chargestate: g = cs_Eform - T*dS_vib(T)  (core/defect_vibrational_TdS.m:
%          the chargestate's table in cs_formation_vibrational_entropy, else
%          the KROGER per-atom estimate, 'Quantum' scaled by conditions.vibent_f_S),
%          N = cs_tot_prefactor, D from cs_Do*exp(-cs_Emigration/kBT) and,
%          with conditions.diffusion_anisotropy_flag = 'On', the shape of
%          its diffusion tensor (core/diffusion_coefficients.m):
%            sp.D       3D capture diffusivity (reaction and precipitate rates)
%            sp.D_axes  principal values along e1, e2, e3 (a*, b, c), Ns x 3;
%                       a pair reacts with the capture diffusivity of the
%                       sum of the two tensors
%            sp.D_depth along conditions.depth_direction (KROGER.D3RP1D fluxes)
%          all equal to cs_Do*exp(-cs_Emigration/kBT) for isotropic tensors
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
TdS_vibrational = defect_vibrational_TdS(defects, conditions, kT, T);   % T*dS_vib of every database chargestate (core/defect_vibrational_TdS.m)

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
D_axes = zeros(K, 3);
D_depth = zeros(K, 1);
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
        % localized carrier: a drift mobility (Einstein relation, as for the
        % band carriers) or a hopping diffusivity, not both
        hasMobility = mu300(k) > 0;
        hasHopping = hopD0(k) > 0;
        if hasMobility && hasHopping
            error('kinetic_species: localized carrier %s has both carrier_mu300 and carrier_hop_D0; give one of them', names{k})
        end
        if hasMobility
            D(k) = mu300(k)*(T/300)^muTexp(k)*kT;
        else
            D(k) = hopD0(k)*exp(-hopEm(k)/kT);
        end
    end
    D_axes(k, :) = D(k);
    D_depth(k) = D(k);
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
diffusion = diffusion_coefficients(defects, conditions, T);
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
        g(end+1, 1) = defects.cs_Eform(k) - TdS_vibrational(k);
        lnN(end+1, 1) = log(defects.cs_tot_prefactor(k));
        D(end+1, 1) = diffusion.D_capture(k);
        D_axes(end+1, :) = diffusion.D_axes(k, :);
        D_depth(end+1, 1) = diffusion.D_depth(k);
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
sp.D_axes = D_axes;
sp.D_depth = D_depth;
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
