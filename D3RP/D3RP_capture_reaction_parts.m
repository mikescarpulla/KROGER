function [carrier, other, product] = D3RP_capture_reaction_parts(model, r)
% The band carrier, the other reactant and the product of a capture
% reaction r of model.rx (two reactants, one of them a band carrier, one
% product), or empty values when r is not of that form.  An SRH reaction
% (rcode 3) names its carrier in rx.jb.
% pyKROGER: pykroger.d3rp.trap_tunneling._capture_parts
rx = model.rx;
carrier = [];
other = [];
product = [];
reactants = rx.reac{r};
products = rx.prod{r};
if numel(reactants) ~= 2 || numel(products) ~= 1
    return
end
band = [];
if rx.rcode(r) == 3
    band = rx.jb(r);
else
    bandCarriers = [model.ie, model.ih];
    isBand = ismember(reactants, bandCarriers);
    if sum(isBand) == 1
        band = reactants(isBand);
    end
end
if isempty(band)
    return
end
others = reactants(reactants ~= band);
if numel(others) ~= 1
    return
end
carrier = band;
other = others;
product = products(1);
end
