function [n, p, sth1, sth2] = carrier_legacy_totals(c, cl)
% Carrier totals in the form of the KROGER solution fields:
%   n    = sum of all band electrons (all CB valleys)
%   p    = sum of all band holes (all valence bands)
%   sth1 = first localized hole-like carrier (0 if none)
%   sth2 = second localized hole-like carrier (0 if none)
% c is K x J (carrier_concentrations.m), cl the carrier list.  Self-trapped
% electrons and further localized holes are only in the full carrier
% output (rows of c).
J = size(c, 2);
isBandE = cl.is_band & cl.is_electron;
isBandH = cl.is_band & ~cl.is_electron;
locH = find(~cl.is_band & ~cl.is_electron);
n = sum(c(isBandE, :), 1);
p = sum(c(isBandH, :), 1);
sth1 = zeros(1, J);
sth2 = zeros(1, J);
hasOne = numel(locH) >= 1;
if hasOne
    sth1 = c(locH(1), :);
end
hasTwo = numel(locH) >= 2;
if hasTwo
    sth2 = c(locH(2), :);
end
end
