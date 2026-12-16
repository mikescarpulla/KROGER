function change = D3RP_defect_generation_factor_change(setup, t, tNext)
% Largest change of a defect source's relative rate between t (right limit)
% and tNext (D3RP_defect_generation_setup.m).  Python:
% pykroger.d3rp.defect_generation.largest_factor_change.
change = 0;
for k = 1:numel(setup.sources)
    entry = setup.sources{k};
    delta = abs(D3RP_table_value(entry.times, entry.factors, tNext) - D3RP_table_value(entry.times, entry.factors, t, 'after'));
    change = max(change, delta);
end
end
