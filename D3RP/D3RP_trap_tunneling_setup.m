function setup = D3RP_trap_tunneling_setup(model, conditions, mesh, barrier)
% The exchange of carriers between the metal of a Schottky contact and traps
% near it (conditions.schottky_trap_tunneling_reactions; off by default: []
% when there are none), at one barrier (D3RP_barrier_make.m; default the
% left electron barrier).  Each named reaction is an electron capture X + e
% -> X- or a hole capture X + h -> X+ (one band carrier and one other
% reactant, one product); the reactions that capture the barrier's carrier
% are kept ([] when none does).  The traps within
% conditions.schottky_trap_tunneling_depth_nm of the contact (default 20 nm)
% trade carriers with the metal at their own level, through the barrier
% (D3RP_trap_tunneling_terms.m).
% Returns a struct:
%   reactions    indices of the reactions in model.rx (column)
%   trap         the empty trap species X of each reaction (column)
%   filled       the filled trap species X- of each reaction (column)
%   ln_kf        ln kf of each reaction (cm3/s)
%   ln_K         ln(kb/kf) of each reaction (cm^-3)
%   ln_N         ln of the carrier's effective density of states
%   depth_nm     the depth of the traps that exchange electrons (nm)
%   num_nodes    the nodes 1..num_nodes within the depth (at least 2)
%   coupling     the multiplier of the exchange
%                (conditions.schottky_trap_tunneling_coupling, default 1)
%   sub_points   midpoints per cell of the WKB integral
%   names        the names of the kept reactions
%   barrier      the barrier
% pyKROGER: pykroger.d3rp.trap_tunneling.trap_tunneling_setup
field = 'schottky_trap_tunneling_reactions';
names = D3RP_reaction_name_list(conditions, field);
setup = [];
if isempty(names)
    return
end
if nargin < 4 || isempty(barrier)
    barrier = D3RP_barrier_make(model, conditions, 'left electron');
end
carrierSpecies = barrier.species;
count = numel(names);
reactions = zeros(count, 1);
traps = zeros(count, 1);
filled = zeros(count, 1);
kept = false(count, 1);
for k = 1:count
    r = local_reaction_index(model, names{k}, field);
    [carrier, other, product] = D3RP_capture_reaction_parts(model, r);
    if isempty(carrier) || (carrier ~= model.ie && carrier ~= model.ih)
        error('D3RP:trapTunneling', 'conditions.%s: reaction %s is not an electron capture X + e -> X- or a hole capture X + h -> X+', field, names{k});
    end
    reactions(k) = r;
    traps(k) = other;
    filled(k) = product;
    kept(k) = carrier == carrierSpecies;
end
if ~any(kept)
    return
end
reactions = reactions(kept);
traps = traps(kept);
filled = filled(kept);
names = names(kept);
depth_nm = local_number(conditions, 'schottky_trap_tunneling_depth_nm', 20);
x_nm = D3RP_barrier_frame_positions_nm(barrier, mesh.x);
num_nodes = sum(x_nm <= depth_nm);
num_nodes = min(max(num_nodes, 2), numel(x_nm));
setup = struct();
setup.reactions = reactions;
setup.trap = traps;
setup.filled = filled;
setup.ln_kf = model.rx.lkf(reactions);
setup.ln_K = model.rx.lkb(reactions) - model.rx.lkf(reactions);
setup.ln_N = model.lnN(carrierSpecies);
setup.depth_nm = depth_nm;
setup.num_nodes = num_nodes;
setup.coupling = local_number(conditions, 'schottky_trap_tunneling_coupling', 1);
setup.sub_points = 8;
setup.names = names;
setup.barrier = barrier;
end


function r = local_reaction_index(model, name, field)
r = find(strcmp(model.rx.label, name), 1);
if isempty(r)
    error('D3RP:trapTunneling', 'conditions.%s: no simulated reaction named %s', field, name);
end
end


function value = local_number(conditions, field, default)
value = default;
if isfield(conditions, field) && ~isempty(conditions.(field))
    value = double(conditions.(field)(1));
end
end
