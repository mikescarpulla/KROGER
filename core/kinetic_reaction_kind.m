function kind = kinetic_reaction_kind(reactants, products, species)
% The kind of the reaction with these reactant and product species indices
% in the species struct of kinetic_species (pyKROGER:
% kinetics.frozen_processes.reaction_kind):
%   'band'             only band carriers take part (radiative and Auger
%                      recombination, interband transfer)
%   'charge_exchange'  no defect takes part (self-trapping, polaron
%                      recombination), or one defect becomes another
%                      chargestate of the same defect (capture and emission)
%   'defect_reaction'  everything else: a defect's identity changes
% conditions.frozen_processes (kinetic_frozen_processes.m) freezes reactions
% by their kind.
isCarrier = species.carrier(:) > 0;
isBandSpecies = false(numel(isCarrier), 1);
isBandSpecies(species.icar(species.car_is_band)) = true;
everything = [reactants(:); products(:)];
if all(isBandSpecies(everything))
    kind = 'band';
    return
end
defectReactants = reactants(~isCarrier(reactants));
defectProducts = products(~isCarrier(products));
noDefect = isempty(defectReactants) && isempty(defectProducts);
if noDefect
    kind = 'charge_exchange';
    return
end
oneEach = (numel(defectReactants) == 1) && (numel(defectProducts) == 1);
if oneEach
    sameFamily = species.fam(defectReactants) == species.fam(defectProducts);
    if sameFamily
        kind = 'charge_exchange';
        return
    end
end
kind = 'defect_reaction';
end
