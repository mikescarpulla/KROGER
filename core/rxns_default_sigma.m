function [sigma_n, sigma_p] = rxns_default_sigma(q, gen)
% SRH capture cross sections (cm2) by Coulomb character.
%   sigma_n(q): electron capture by a center in charge state q  (q -> q-1)
%   sigma_p(q): hole capture by a center in charge state q      (q -> q+1)
% A center is attractive to an electron for q > 0, neutral for q = 0 and
% repulsive for q < 0 (the mirror image for a hole).
%
% rxns_default_sigma(q)        attractive 1e-14, neutral 1e-15, repulsive
%                              1e-17*100^-(|q|-1).  These are PLACEHOLDERS -
%                              replace with measured / computed values.
% rxns_default_sigma(q, gen)   the values of the reaction generation
%                              parameters gen (rxns_generate.m) when gen holds
%                              all three of capture_sigma_attractive_cm2,
%                              capture_sigma_neutral_cm2 and
%                              capture_sigma_repulsive_cm2 (one value each,
%                              whatever |q|); the placeholders otherwise
q = q(:);
if nargin < 2
    gen = struct();
end
values = rxns_capture_sigma_values(gen);
if isempty(values)
    sigma_n = 1e-15*ones(size(q));
    sigma_p = 1e-15*ones(size(q));
    pos = q > 0;
    neg = q < 0;
    sigma_n(pos) = 1e-14;
    sigma_n(neg) = 1e-17*100.^(-(abs(q(neg)) - 1));
    sigma_p(neg) = 1e-14;
    sigma_p(pos) = 1e-17*100.^(-(abs(q(pos)) - 1));
    return
end
sigma_n = values.neutral*ones(size(q));
sigma_p = values.neutral*ones(size(q));
sigma_n(q > 0) = values.attractive;
sigma_n(q < 0) = values.repulsive;
sigma_p(q < 0) = values.attractive;
sigma_p(q > 0) = values.repulsive;
end

function values = rxns_capture_sigma_values(gen)
% The three cross sections of gen, or [] when gen gives none of them
values = [];
fields = {'capture_sigma_attractive_cm2', 'capture_sigma_neutral_cm2', 'capture_sigma_repulsive_cm2'};
present = isfield(gen, fields);
if ~any(present)
    return
end
if ~all(present)
    error('rxns_default_sigma: gen gives %s but not %s; give all three capture cross sections or none', strjoin(fields(present), ', '), strjoin(fields(~present), ', '))
end
for k = 1:3
    value = gen.(fields{k});
    isGood = isnumeric(value) && isscalar(value) && isfinite(value) && value >= 0;
    if ~isGood
        error('rxns_default_sigma: gen.%s must be one number >= 0 (cm2)', fields{k})
    end
end
values.attractive = gen.capture_sigma_attractive_cm2;
values.neutral = gen.capture_sigma_neutral_cm2;
values.repulsive = gen.capture_sigma_repulsive_cm2;
end
