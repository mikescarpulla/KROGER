function mu = D3RP_constant_ambient_mu(T, ambient, conditions, defects)
% Ambient with fixed element chemical potentials, for
% conditions.ambient_mu_function: the ambient value itself is the
% 1 x num_elements vector of mu (eV), NaN for elements the ambient does not
% set.  T and conditions are not used.
mu = reshape(ambient, 1, defects.num_elements);
end
