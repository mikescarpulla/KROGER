function setup = D3RP_field_enhancement_setup(model, conditions)
% The field dependence of the capture and emission of chosen traps (off by
% default: [] when there are none):
%  - conditions.trap_field_enhancement_reactions (Hurkx): the forward and
%    backward rates both times 1 + Gamma(F) at each node
%    (D3RP_hurkx_gamma_with_depth.m), so detailed balance holds;
%  - conditions.trap_poole_frenkel_reactions (Poole-Frenkel lowering of a
%    Coulomb well): the emission (backward) rate times exp(dE/kT),
%    dE = sqrt(q |F|/(pi eps0 eps_r)) (at most the depth of the level),
%    eps_r = conditions.trap_poole_frenkel_eps_r (default conditions.eps_r);
%    a reaction in both lists has Gamma at the lowered depth.
% Each named reaction is the capture of one band carrier by one other
% reactant (SRH form).  Returns a struct:
%   reactions      indices of the reactions in model.rx (column)
%   depth_eV       the depth of each level from its carrier's band,
%                  -kT ln(K/N), K = kb/kf of the reaction, N the carrier's
%                  effective density of states
%   mass           the tunneling mass / m0 of each reaction's carrier
%                  (NaN without Hurkx): trap_field_enhancement_mass_electron
%                  (default schottky_tunneling_mass) or
%                  trap_field_enhancement_mass_hole (default
%                  schottky_tunneling_mass_hole; D3RP_barrier_tunneling_mass.m)
%   hurkx, poole_frenkel   logical, which of the two each reaction has
%   poole_frenkel_beta     dE = beta sqrt(|F|), F in V/cm (eV)
%   names          the reaction names (Hurkx ones first)
% pyKROGER: pykroger.d3rp.trap_tunneling.field_enhancement_setup
hurkxField = 'trap_field_enhancement_reactions';
pfField = 'trap_poole_frenkel_reactions';
hurkxNames = D3RP_reaction_name_list(conditions, hurkxField);
pfNames = D3RP_reaction_name_list(conditions, pfField);
setup = [];
if isempty(hurkxNames) && isempty(pfNames)
    return
end
names = hurkxNames;
for k = 1:numel(pfNames)
    if ~any(strcmp(names, pfNames{k}))
        names{end+1} = pfNames{k};
    end
end
ie = model.ie;
ih = [];
if isfield(model, 'ih')
    ih = model.ih;
end
count = numel(names);
hurkx = false(count, 1);
pooleFrenkel = false(count, 1);
for k = 1:count
    hurkx(k) = any(strcmp(hurkxNames, names{k}));
    pooleFrenkel(k) = any(strcmp(pfNames, names{k}));
end
massElectron = NaN;
massHole = NaN;
if any(hurkx)
    massElectron = D3RP_barrier_tunneling_mass(conditions, 'electron', 'trap_field_enhancement_mass_electron');
    massHole = D3RP_barrier_tunneling_mass(conditions, 'hole', 'trap_field_enhancement_mass_hole');
end
kT = conditions.kB*conditions.T_anneal;
bandCarriers = [ie, ih];
reactions = zeros(count, 1);
depth = zeros(count, 1);
mass = zeros(count, 1);
carriers = zeros(count, 1);
for k = 1:count
    field = pfField;
    if hurkx(k)
        field = hurkxField;
    end
    r = find(strcmp(model.rx.label, names{k}), 1);
    if isempty(r)
        error('D3RP:fieldEnhancement', 'conditions.%s: no simulated reaction named %s', field, names{k});
    end
    carrier = D3RP_capture_reaction_parts(model, r);
    isBandCarrier = any(carrier == bandCarriers);
    if isempty(carrier) || ~isBandCarrier
        error('D3RP:fieldEnhancement', 'conditions.%s: reaction %s is not the capture of a band carrier by a trap', field, names{k});
    end
    lnK = model.rx.lkb(r) - model.rx.lkf(r);
    reactions(k) = r;
    carriers(k) = carrier;
    depth(k) = -kT*(lnK - model.lnN(carrier));
    if carrier == ie
        mass(k) = massElectron;
    else
        mass(k) = massHole;
    end
end
if any(~(mass(hurkx) > 0))
    error('D3RP:fieldEnhancement', 'conditions.%s: the tunneling mass of a carrier is missing (trap_field_enhancement_mass_electron / _hole)', hurkxField);
end
epsR = conditions.eps_r;
if isfield(conditions, 'trap_poole_frenkel_eps_r') && ~isempty(conditions.trap_poole_frenkel_eps_r)
    epsR = conditions.trap_poole_frenkel_eps_r;
end
if any(pooleFrenkel) && ~(epsR > 0)
    error('D3RP:fieldEnhancement', 'conditions.trap_poole_frenkel_eps_r: the relative permittivity must be positive');
end
si = D3RP_si_constants();
setup = struct();
setup.reactions = reactions;
setup.depth_eV = depth;
setup.mass = mass;
setup.carrier = carriers;
setup.names = names;
setup.hurkx = hurkx;
setup.poole_frenkel = pooleFrenkel;
% dE = sqrt(q F/(pi eps0 eps_r)) (eV, F in V/m) = beta sqrt(F), F in V/cm
setup.poole_frenkel_beta = sqrt(si.elementary_charge_C*100/(pi*si.vacuum_permittivity_F_m*epsR));
end
