function setup = D3RP_field_enhancement_setup(model, conditions)
% The field enhancement of the capture and emission of chosen traps
% (conditions.trap_field_enhancement_reactions; off by default: [] when
% there are none).  Each named reaction is the capture of one band carrier
% by one other reactant (SRH form); its forward and backward rates are both
% multiplied by 1 + Gamma(F) at each node (D3RP_hurkx_gamma.m), so detailed
% balance holds.  Returns a struct:
%   reactions  indices of the reactions in model.rx (column)
%   depth_eV   the depth of each level from its carrier's band,
%              -kT ln(K/N), K = kb/kf of the reaction, N the carrier's
%              effective density of states
%   mass       the tunneling mass / m0 of each reaction's carrier:
%              trap_field_enhancement_mass_electron (default
%              schottky_tunneling_mass) or trap_field_enhancement_mass_hole
%   names      the reaction names
% pyKROGER: pykroger.d3rp.trap_tunneling.field_enhancement_setup
field = 'trap_field_enhancement_reactions';
names = D3RP_reaction_name_list(conditions, field);
setup = [];
if isempty(names)
    return
end
ie = model.ie;
ih = [];
if isfield(model, 'ih')
    ih = model.ih;
end
massElectron = local_number(conditions, 'trap_field_enhancement_mass_electron', local_number(conditions, 'schottky_tunneling_mass', NaN));
massHole = local_number(conditions, 'trap_field_enhancement_mass_hole', NaN);
kT = conditions.kB*conditions.T_anneal;
bandCarriers = [ie, ih];
count = numel(names);
reactions = zeros(count, 1);
depth = zeros(count, 1);
mass = zeros(count, 1);
for k = 1:count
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
    depth(k) = -kT*(lnK - model.lnN(carrier));
    if carrier == ie
        mass(k) = massElectron;
    else
        mass(k) = massHole;
    end
end
if any(~(mass > 0))
    error('D3RP:fieldEnhancement', 'conditions.%s: the tunneling mass of a carrier is missing (trap_field_enhancement_mass_electron / _hole)', field);
end
setup = struct();
setup.reactions = reactions;
setup.depth_eV = depth;
setup.mass = mass;
setup.names = names;
end


function value = local_number(conditions, field, default)
value = default;
if isfield(conditions, field) && ~isempty(conditions.(field))
    value = double(conditions.(field)(1));
end
end
