function rl = rxns_add(rl, reac, prod, rate_type, par, name, category)
% Adds one reaction to a reaction list (see rxns_new).
%
%   reac, prod : cellstr of species names; repeat a name for a
%                stoichiometric coefficient > 1, e.g. {'h^{+}', 'h^{+}'};
%                {} for no products.  Defect chargestates use the database
%                names (defects.cs_names); electronic carriers use the
%                names of conditions.carrier_names (e.g. 'e^{-}', 'h^{+}',
%                'STH_{1}^{+1}').
%   rate_type  : forward rate constant kf
%                'diffusion' : kf = 4*pi*rc*(DA+DB)*fCoulomb*exp(-Ea/kBT)
%                              (exactly two reactants; DA, DB from the
%                              defect database at the anneal temperature)
%                'arrhenius' : kf = k0*exp(-Ea/kBT)
%                'SRH'       : kf = sigma*vth*exp(-Ea/kBT); vth of the
%                              electron or hole among the reactants
%   par        : struct with any of
%                k0 (s^-1 or cm3/s), sigma (cm2), capture_radius (cm),
%                coulomb_flag (1/0, Debye-Smoluchowski factor, default 1),
%                E_activation (eV, default 0),
%                kb_mode ('DetailedBalance' (default), 'Eb_attempt', 'delta_G'),
%                kb_k0 (attempt frequency for 'Eb_attempt', s^-1),
%                delta_G (eV, only for kb_mode 'delta_G': a user-specified
%                standard reaction free energy replacing the one computed
%                from the defect database),
%                open (default true), frozen (default false), note
%   name       : label of the reaction (optional)
%   category   : 'SRH_e', 'SRH_h', 'band_to_band', 'auger', 'interband',
%                'self_trapping', 'polaron_recombination', 'relaxation',
%                'complex', 'frenkel', 'complex_frenkel', 'user' (default)
if nargin < 5
    par = struct();
end
if nargin < 6
    name = '';
end
if nargin < 7
    category = 'user';
end
if ischar(reac)
    reac = {reac};
end
if ischar(prod)
    prod = {prod};
end
known = {'diffusion', 'arrhenius', 'SRH'};
isKnown = any(strcmp(known, rate_type));
if ~isKnown
    error('rxns_add: unknown rate_type %s', rate_type)
end
rl.reac{end+1, 1} = reac(:)';
rl.prod{end+1, 1} = prod(:)';
rl.rate_type{end+1, 1} = rate_type;
rl.k0(end+1, 1) = local_field(par, 'k0', NaN);
rl.sigma(end+1, 1) = local_field(par, 'sigma', NaN);
rl.capture_radius(end+1, 1) = local_field(par, 'capture_radius', NaN);
rl.coulomb_flag(end+1, 1) = local_field(par, 'coulomb_flag', 1);
rl.E_activation(end+1, 1) = local_field(par, 'E_activation', 0);
rl.kb_mode{end+1, 1} = local_field(par, 'kb_mode', 'DetailedBalance');
rl.kb_k0(end+1, 1) = local_field(par, 'kb_k0', NaN);
rl.delta_G(end+1, 1) = local_field(par, 'delta_G', NaN);
rl.open(end+1, 1) = local_field(par, 'open', true);
rl.frozen(end+1, 1) = local_field(par, 'frozen', false);
rl.notes{end+1, 1} = local_field(par, 'note', '');
noName = isempty(name);
if noName
    sr = strjoin(reac, ' + ');
    sp = strjoin(prod, ' + ');
    if isempty(reac)
        sr = '0';
    end
    if isempty(prod)
        sp = '0';
    end
    name = sprintf('%s -> %s', sr, sp);
end
rl.name{end+1, 1} = name;
rl.category{end+1, 1} = category;
end


function v = local_field(s, f, dflt)
v = dflt;
hasIt = isfield(s, f);
if hasIt
    v = s.(f);
end
end
