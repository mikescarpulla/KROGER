function source = DK_generation_source(name, species, coefficients, time, rate)
% One generation source of KROGER.DK (conditions.DK_generation), e.g.
%   electron-hole pairs:   DK_generation_source('e-h pairs', {'e^{-}', 'h^{+}'}, [1 1], [], 1e20)
%   Frenkel pairs (radiation damage):
%                          DK_generation_source('Cd Frenkel pairs', {'V_{Cd}^{-2}', 'Cd_{i,Te}^{+2}'}, [1 1], [0 3600 3600.001], [1e14 1e14 0])
%   implanted atoms:       DK_generation_source('Te implant', {'Te_{I,split}^{0}'}, 1, [0 100], [1e15 1e15])
% name          label of the source (outputs: sol.generation_names)
% species       cell array of species names (sol.names; 'e'/'n' and 'h'/'p'
%               name the band carriers)
% coefficients  number of each species created per event; the event must
%               carry no net charge (charged implants come with carriers)
% time, rate    events cm^-3 s^-1, piecewise linear in time and zero outside
%               the time range; time = [] with a scalar rate: always on
% Sources are combined as a struct array:
%   conditions.DK_generation = [DK_generation_source(...), DK_generation_source(...)];
source.name = name;
source.species = cellstr(species);
source.coefficients = coefficients(:)';
source.time = time(:)';
source.rate = rate(:)';
if numel(source.coefficients) ~= numel(source.species)
    error('DK_generation_source: give one coefficient per species')
end
hasTable = ~isempty(source.time);
if hasTable && numel(source.time) ~= numel(source.rate)
    error('DK_generation_source: give one rate per time')
end
end
