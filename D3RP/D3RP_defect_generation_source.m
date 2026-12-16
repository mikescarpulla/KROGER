function source = D3RP_defect_generation_source(setup, x, t)
% Particles made per unit area in each control volume (Ns x J, cm^-2 s^-1)
% at time t by the sources of D3RP_defect_generation_setup.m.
% Python: pykroger.d3rp.defect_generation.defect_generation_source.
J = numel(x);
source = zeros(setup.Ns, J);
for k = 1:numel(setup.sources)
    entry = setup.sources{k};
    factor = D3RP_table_value(entry.times, entry.factors, t);
    if factor == 0
        continue
    end
    cells = D3RP_profile_cell_integrals(entry.x_table, entry.values, x)*factor;
    for s = 1:numel(entry.species)
        source(entry.species(s), :) = source(entry.species(s), :) + entry.rate(s)*cells';
    end
end
end
