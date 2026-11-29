function cl = carrier_list(Ec, Ev, Nc, Nv, conditions)
% Electronic carriers of the material at one temperature: band carriers
% (any number of conduction-band valleys and valence bands) and localized
% carriers (self-trapped electrons and holes, small polarons on lattice
% sites).  Used by carrier_concentrations.m and by KROGER.D3RP1D.
%
% Ec, Ev, Nc, Nv : band edges (eV, KROGER scale) and effective densities of
%                  states (cm^-3) of the reference CB and VB at this T
%
% Carrier specification (parallel vectors in conditions, one entry per carrier):
%   carrier_names      {'e^{-}', 'h^{+}', 'STH_{1}^{+1}', ...}
%   carrier_kind       'band' (3D parabolic band, Fermi-Dirac F_1/2) or
%                      'localized' (one carrier per site, lattice-gas /
%                      Fermi-function statistics)
%   carrier_q          -1 (electron-like) or +1 (hole-like)
%   carrier_band_ref   'CB' or 'VB': band edge the level is measured from
%   carrier_dE         level relative to that edge, in electron energy (eV):
%                        band electrons in a higher valley: +dE above Ec
%                        split-off / lower hole band: -dE below Ev
%                        self-trapped hole: +E_relax above Ev
%                        self-trapped electron: -E_relax below Ec
%   carrier_N_ratio    band carriers: DOS = N_ratio*Nc (CB) or N_ratio*Nv (VB)
%                      (e.g. heavy/light hole split of Nv, valley DOS ratio)
%   carrier_site_index localized carriers: site density = num_sites(index)
%   carrier_degen      localized carriers: internal degeneracy g of an
%                      occupied site (default 1)
% Unused entries may be NaN.
%
% If conditions has no carrier_names, the list is the legacy KROGER set:
% e-, h+ and, if sth_flag == 1, STH1 and STH2 with E_relax_sth1/2 on
% num_sites(3) and num_sites(4).
%
% Returned (derived, at this T; nothing is stored back into conditions):
%   cl.names, cl.kind, cl.band_ref  (K x 1 cell)
%   cl.q, cl.E, cl.N, cl.degen      (K x 1)  E = level (eV), N = Boltzmann
%                                   prefactor (DOS, or degen*site density)
%   cl.is_band, cl.is_electron      (K x 1 logical)
%   cl.sgn                          (K x 1)  +1 electron-like: eta = (EF-E)/kBT
%                                            -1 hole-like:     eta = (E-EF)/kBT
%   cl.K                            number of carriers
hasSpec = isfield(conditions, 'carrier_names');
if hasSpec
    names = local_cellcol(conditions.carrier_names);
    K = numel(names);
    kind = local_cellcol(conditions.carrier_kind);
    q = local_numcol(conditions.carrier_q, K, NaN);
    band_ref = local_cellcol(conditions.carrier_band_ref);
    dE = local_numcol(conditions.carrier_dE, K, 0);
    Nratio = local_numcol(local_opt(conditions, 'carrier_N_ratio', NaN), K, NaN);
    site = local_numcol(local_opt(conditions, 'carrier_site_index', NaN), K, NaN);
    degen = local_numcol(local_opt(conditions, 'carrier_degen', 1), K, 1);
else
    names = {'e^{-}'; 'h^{+}'};
    kind = {'band'; 'band'};
    q = [-1; 1];
    band_ref = {'CB'; 'VB'};
    dE = [0; 0];
    Nratio = [1; 1];
    site = [NaN; NaN];
    degen = [1; 1];
    useSTH = isfield(conditions, 'sth_flag');
    if useSTH
        useSTH = conditions.sth_flag == 1;
    end
    if useSTH
        names = [names; {'STH_{1}^{+1}'; 'STH_{2}^{+1}'}];
        kind = [kind; {'localized'; 'localized'}];
        q = [q; 1; 1];
        band_ref = [band_ref; {'VB'; 'VB'}];
        dE = [dE; conditions.E_relax_sth1; conditions.E_relax_sth2];
        Nratio = [Nratio; NaN; NaN];
        site = [site; 3; 4];
        degen = [degen; 1; 1];
    end
    K = numel(names);
end
sizesOK = (numel(kind) == K) && (numel(band_ref) == K);
if ~sizesOK
    error('carrier_list: carrier_names, carrier_kind and carrier_band_ref must have the same length')
end

cl = struct();
cl.K = K;
cl.names = names;
cl.kind = kind;
cl.band_ref = band_ref;
cl.q = q;
cl.degen = degen;
cl.is_band = strcmp(kind, 'band');
isLoc = strcmp(kind, 'localized');
badKind = ~all(cl.is_band | isLoc);
if badKind
    error('carrier_list: carrier_kind must be band or localized')
end
badQ = any(abs(q) ~= 1);
if badQ
    error('carrier_list: carrier_q must be -1 or +1')
end
cl.is_electron = q < 0;
cl.sgn = -q;
isCB = strcmp(band_ref, 'CB');
isVB = strcmp(band_ref, 'VB');
badRef = ~all(isCB | isVB);
if badRef
    error('carrier_list: carrier_band_ref must be CB or VB')
end
cl.E = zeros(K, 1);
cl.E(isCB) = Ec + dE(isCB);
cl.E(isVB) = Ev + dE(isVB);
cl.N = zeros(K, 1);
for k = 1:K
    if cl.is_band(k)
        hasRatio = Nratio(k) > 0;
        if ~hasRatio
            error('carrier_list: band carrier %s needs carrier_N_ratio > 0', names{k})
        end
        if isCB(k)
            cl.N(k) = Nratio(k)*Nc;
        else
            cl.N(k) = Nratio(k)*Nv;
        end
    else
        badSite = ~(site(k) >= 1) || (site(k) > numel(conditions.num_sites));
        if badSite
            error('carrier_list: localized carrier %s needs a valid carrier_site_index into num_sites', names{k})
        end
        cl.N(k) = degen(k)*conditions.num_sites(site(k));
    end
end
end


function v = local_opt(s, f, dflt)
v = dflt;
hasIt = isfield(s, f);
if hasIt
    v = s.(f);
end
end


function c = local_cellcol(v)
isCell = iscell(v);
if isCell
    c = v(:);
else
    c = cellstr(v);
    c = c(:);
end
end


function v = local_numcol(v, K, dflt)
v = double(v(:));
isOne = numel(v) == 1;
if isOne
    v = v*ones(K, 1);
end
bad = numel(v) ~= K;
if bad
    error('carrier_list: every carrier_* vector must have one entry per carrier')
end
v(isnan(v)) = dflt;
end
