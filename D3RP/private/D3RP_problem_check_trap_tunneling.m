function report = D3RP_problem_check_trap_tunneling(conditions, rxns, solver, report)
% Pre-run checks of conditions.schottky_trap_tunneling_* and
% trap_field_enhancement_* (D3RP_trap_tunneling_setup.m,
% D3RP_field_enhancement_setup.m), called by D3RP_problem_check.m.  Errors:
% a name that is not a reaction of the rxns database, a metal-exchange
% reaction that is not an electron capture X + e -> X- (or, with
% conditions.schottky_barriers, a hole capture X + h -> X+), a field-enhanced
% reaction that is not the capture of a band carrier by a trap, a missing
% tunneling mass of its carrier; with metal exchange, a missing
% schottky_tunneling_mass or schottky_ifl_eps_r, no Schottky barrier at the
% left contact (with conditions.schottky_barriers: a captured carrier with no
% named barrier, and D3RP_problem_check_named_barriers.m for the barriers of
% the captured carriers), the symmetric half wafer, a depth that is not one positive
% number or a coupling that is not one number >= 0.
% pyKROGER: pykroger.d3rp.problem_check (_check_trap_tunneling, same messages).
electron = 'e^{-}';
hole = 'h^{+}';
trapNames = D3RP_reaction_name_list(conditions, 'schottky_trap_tunneling_reactions');
enhancedNames = D3RP_reaction_name_list(conditions, 'trap_field_enhancement_reactions');
fields = {'schottky_trap_tunneling_reactions', 'trap_field_enhancement_reactions'};
nameLists = {trapNames, enhancedNames};
namedBarriers = isfield(conditions, 'schottky_barriers');
trapCarriers = {electron};
if namedBarriers
    trapCarriers = {electron, hole};
end
carrierLists = {trapCarriers, {electron, hole}};
usedCarriers = {};
for f = 1:2
    field = fields{f};
    names = nameLists{f};
    carriers = carrierLists{f};
    isTrapField = f == 2;
    for k = 1:numel(names)
        name = names{k};
        if isempty(rxns)
            continue
        end
        [found, reactants, products] = local_reaction_sides(rxns, name);
        if ~found
            report.errors{end+1} = sprintf('conditions.%s: %s is not a reaction of the rxns database', field, name);
            continue
        end
        band = reactants(ismember(reactants, carriers));
        if numel(reactants) ~= 2 || numel(products) ~= 1 || numel(band) ~= 1
            if isTrapField
                kind = 'the capture of a band carrier by a trap (two reactants, one of them e^{-} or h^{+}, one product)';
            elseif namedBarriers
                kind = 'an electron capture X + e -> X- or a hole capture X + h -> X+ (two reactants, one of them e^{-} or h^{+}, one product)';
            else
                kind = 'an electron capture X + e -> X- (two reactants, one of them e^{-}, one product)';
            end
            report.errors{end+1} = sprintf('conditions.%s: %s is not %s', field, name, kind);
            continue
        end
        if ~isTrapField
            if strcmp(band{1}, electron)
                usedCarriers{end+1} = 'electron';
            else
                usedCarriers{end+1} = 'hole';
            end
        end
        if isTrapField
            hasElectronMass = local_positive_number(conditions, 'trap_field_enhancement_mass_electron') || local_positive_number(conditions, 'schottky_tunneling_mass');
            if strcmp(band{1}, electron) && ~hasElectronMass
                report.errors{end+1} = sprintf('conditions.%s: %s captures electrons and needs trap_field_enhancement_mass_electron (or schottky_tunneling_mass), the tunneling mass / m0, one positive number', field, name);
            end
            hasHoleMass = local_positive_number(conditions, 'trap_field_enhancement_mass_hole') || local_positive_number(conditions, 'schottky_tunneling_mass_hole');
            if strcmp(band{1}, hole) && ~hasHoleMass
                report.errors{end+1} = sprintf('conditions.%s: %s captures holes and needs trap_field_enhancement_mass_hole (or schottky_tunneling_mass_hole), the hole tunneling mass / m0, one positive number', field, name);
            end
        end
    end
end
if isempty(trapNames)
    return
end
field = 'schottky_trap_tunneling_reactions';
if namedBarriers
    usedCarriers = sort(unique(usedCarriers));
    covered = {};
    names = D3RP_barrier_names(conditions);
    for k = 1:numel(names)
        [~, carrier, ok] = D3RP_barrier_parse_name(names{k});
        if ok
            covered{end+1} = carrier;
        end
    end
    for k = 1:numel(usedCarriers)
        if ~any(strcmp(covered, usedCarriers{k}))
            report.errors{end+1} = sprintf('%s: a reaction captures %ss but conditions.schottky_barriers names no %s barrier', field, usedCarriers{k}, usedCarriers{k});
        end
    end
    report = D3RP_problem_check_named_barriers(conditions, field, false, report, usedCarriers);
else
    needed = {'schottky_tunneling_mass', 'schottky_ifl_eps_r'};
    meanings = {'the tunneling effective mass / m0', 'the relative permittivity of the image-force lowering'};
    for k = 1:numel(needed)
        if ~local_positive_number(conditions, needed{k})
            report.errors{end+1} = sprintf('%s needs conditions.%s (%s), one positive number', field, needed{k}, meanings{k});
        end
    end
    if ~strcmp(D3RP_problem_check_reference(conditions, 'left'), 'Ec')
        report.errors{end+1} = sprintf('%s needs a Schottky barrier at the left contact (EFs_ref Ec there): the traps exchange electrons with the left contact only (name others in schottky_barriers)', field);
    end
end
isHalfWafer = isfield(conditions, 'symmetry_flag') && strcmp(conditions.symmetry_flag, 'On');
if strcmp(solver, 'D3RP1D') && isHalfWafer
    report.errors{end+1} = sprintf('%s needs the full wafer (symmetry_flag Off or Auto): the electrons from the metal are part of the current through the contact', field);
end
if isfield(conditions, 'schottky_trap_tunneling_depth_nm') && ~local_positive_number(conditions, 'schottky_trap_tunneling_depth_nm')
    report.errors{end+1} = 'conditions.schottky_trap_tunneling_depth_nm (the depth of the traps that exchange electrons with the metal, nm) must be one positive number';
end
if isfield(conditions, 'schottky_trap_tunneling_coupling')
    value = conditions.schottky_trap_tunneling_coupling;
    isGood = isnumeric(value) && numel(value) == 1 && isfinite(value) && value >= 0;
    if ~isGood
        report.errors{end+1} = 'conditions.schottky_trap_tunneling_coupling (the multiplier of the metal-trap exchange) must be one number >= 0';
    end
end
end


function [found, reactants, products] = local_reaction_sides(rxns, name)
% the reactant and product names of the reaction called name
found = false;
reactants = {};
products = {};
r = find(strcmp(rxns.rxn_names, name), 1);
if isempty(r)
    return
end
found = true;
reactants = local_side(rxns.reactant_names(r, :));
products = local_side(rxns.product_names(r, :));
end


function names = local_side(entries)
names = {};
for k = 1:numel(entries)
    entry = entries{k};
    if ischar(entry) && ~isempty(entry)
        names{end+1} = entry;
    end
end
end


function isPositive = local_positive_number(conditions, field)
isPositive = false;
if ~isfield(conditions, field)
    return
end
value = conditions.(field);
isPositive = isnumeric(value) && numel(value) == 1 && isfinite(value) && value > 0;
end
