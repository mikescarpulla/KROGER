function bc = D3RP_surface_bc(model, conditions, defects, side, E_ref)
% Boundary values at one surface ('left' = front, x = 0; 'right' = back, x = L).
% The surface is held at the anneal temperature, in equilibrium with the
% ambient at that face, and at a pinned surface Fermi level.  The element
% chemical potentials of the ambient come from the function named in
% conditions.ambient_mu_function, called as
%   mu = f(T_anneal, ambient, conditions, defects)
% with ambient = conditions.ambient_left or ambient_right (e.g. pO2 for
% D3RP_Ga2O3_ambient_mu, or the mu vector itself for D3RP_constant_ambient_mu);
% mu is 1 x num_elements, NaN for elements the ambient does not set.
% conditions.mu_surface_extra (optional, NaN = keep) overrides entries.
%   bc.type(i): 0 = no flux, 1 = Dirichlet (surface equilibrium), 2 = Robin
%   bc.c(i)   : surface-equilibrium concentration (cm^-3)
%   bc.v(i)   : surface exchange velocity (cm/s) for Robin species
%   bc.phi    : electrostatic potential psi/kBT at the surface
% Gauge: the electron electrochemical potential at the surfaces is E_ref
% (the initial bulk Fermi level), so psi = 0 in the initial bulk.
% A species exchanges with the ambient only if it is mobile and every
% element it contains (nonzero dm) has a finite chemical potential at this
% surface; species of elements the ambient does not set (e.g. dopants)
% therefore have no-flux conditions.
kT = conditions.kB*conditions.T_anneal;
b = model.bands;
isLeft = strcmp(side, 'left');
if isLeft
    ambient = conditions.ambient_left;
    EFs_val = conditions.EFs_left_eV;
else
    ambient = conditions.ambient_right;
    EFs_val = conditions.EFs_right_eV;
end
mu = feval(conditions.ambient_mu_function, conditions.T_anneal, ambient, conditions, defects);
mu = reshape(mu, 1, defects.num_elements);
hasExtraMu = isfield(conditions, 'mu_surface_extra');
if hasExtraMu
    extra = conditions.mu_surface_extra;
    setIt = ~isnan(extra);
    mu(setIt) = extra(setIt);
end

isEc = strcmp(conditions.EFs_ref, 'Ec');
isEv = strcmp(conditions.EFs_ref, 'Ev');
isBulk = strcmp(conditions.EFs_ref, 'bulk');
if isEc
    EFs = b.Ec - EFs_val;
elseif isEv
    EFs = b.Ev + EFs_val;
elseif isBulk
    EFs = E_ref;
else
    error('conditions.EFs_ref must be Ec, Ev, or bulk')
end

Ns = model.Ns;
bc.type = zeros(Ns, 1);
bc.c = zeros(Ns, 1);
bc.v = zeros(Ns, 1);
useRobin = strcmp(conditions.surface_exchange_flag, 'Robin');
% electronic carriers: mobile ones (band carriers, hopping polarons) are in
% equilibrium with the pinned surface Fermi level; immobile ones get no flux
ccar = carrier_concentrations(EFs, kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
for i = 1:Ns
    isCar = model.carrier(i) > 0;
    if isCar
        isMobileCar = model.D_depth(i) > 0;
        if isMobileCar
            bc.type(i) = 1;
            bc.c(i) = ccar(model.carrier(i));
        end
        continue
    end
    isMobile = model.D_depth(i) > 0;
    els = find(model.dm(i, :) ~= 0);
    canExchange = isMobile && all(~isnan(mu(els)));
    if canExchange
        lnc = model.lnN(i) - (model.g(i) - model.dm(i, els)*mu(els)' + model.q(i)*EFs)/kT;
        bc.c(i) = exp(min(lnc, 690));
        if useRobin
            bc.type(i) = 2;
            bc.v(i) = conditions.surface_velocity_cm_s;
        else
            bc.type(i) = 1;
        end
    end
end
bc.EFs = EFs;
bc.phi = (EFs - E_ref)/kT;
bc.mu = mu;
end
