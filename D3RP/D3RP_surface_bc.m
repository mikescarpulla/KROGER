function bc = D3RP_surface_bc(model, conditions, defects, side, E_ref, EF_bulk)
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
% conditions.EFs_ref is 'Ec', 'Ev' or 'bulk' for both surfaces, or a
% {left, right} pair (e.g. {'Ev', 'bulk'}: left pinned EFs_left_eV above Ev,
% right ohmic), D3RP_surface_EF_reference.m.  'equilibrium' (symmetric half
% wafer only): the surface Fermi level is not pinned but solved at every time
% step from equilibrium of the surface with the ambient and zero field at the
% surface (no surface states or surface charge); bc.c and bc.phi then hold the
% values at the initial bulk Fermi level, the initial state is uniform up to
% the surface, and D3RP_surface_concentrations.m gives the surface values
% at any surface Fermi level (bc.EF_free = true, bc.lnc_at_EF0, bc.E_ref).
%   bc.type(i): 0 = no flux, 1 = Dirichlet (surface equilibrium), 2 = Robin;
%               mobile electronic carriers are Dirichlet unless
%               conditions.carrier_surface_velocity_<side>_cm_s gives them a
%               finite surface recombination velocity (Robin); with
%               conditions.schottky_thermionic_emission_contact the band
%               carriers of a Schottky contact are Robin with their
%               Richardson velocity (D3RP_thermionic_contact_setup.m)
%   bc.image_force_charge(i), bc.image_force_coefficient_eV: the charge of
%               the species with a thermionic contact (0 for the others) and
%               the coefficient of their image-force lowering, applied in
%               D3RP_assemble.m (D3RP_image_force_factor.m)
%   bc.c(i)   : surface-equilibrium concentration (cm^-3)
%   bc.v(i)   : surface exchange velocity (cm/s) for Robin species
%   bc.phi    : electrostatic potential psi/kBT at the surface
% Gauge: the electron electrochemical potential at the surfaces is E_ref
% (the initial bulk Fermi level), so psi = 0 in the initial bulk.
% EF_bulk (optional, default E_ref): the bulk Fermi level of the layer at this
% face of a layered wafer (D3RP_initial_bulk.m); an ohmic face ('bulk') is
% held at it, so its carriers have that layer's bulk values.
% A species exchanges with the ambient only if it is mobile and every
% element it contains (nonzero dm) has a finite chemical potential at this
% surface; species of elements the ambient does not set (e.g. dopants)
% therefore have no-flux conditions.  With site exclusion
% (D3RP_site_exclusion_setup.m) the exchanging species fill the limited
% surface sites with lattice-gas statistics.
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

reference = D3RP_surface_EF_reference(conditions, side);
isEc = strcmp(reference, 'Ec');
isEv = strcmp(reference, 'Ev');
isBulk = strcmp(reference, 'bulk');
isEFFree = strcmp(reference, 'equilibrium');
if isEc
    EFs = b.Ec - EFs_val;
elseif isEv
    EFs = b.Ev + EFs_val;
elseif isBulk
    EFs = E_ref;
    if nargin > 5
        EFs = EF_bulk;
    end
elseif isEFFree
    % 'equilibrium': the surface starts at the bulk Fermi level
    EFs = E_ref;
else
    error('conditions.EFs_ref must be Ec, Ev, bulk or equilibrium (or a {left, right} pair of these)')
end

Ns = model.Ns;
lncDilute = -Inf(Ns, 1);
bc.type = zeros(Ns, 1);
bc.c = zeros(Ns, 1);
bc.v = zeros(Ns, 1);
useRobin = strcmp(conditions.surface_exchange_flag, 'Robin');
% electronic carriers: mobile ones (band carriers, hopping polarons) are in
% equilibrium with the pinned surface Fermi level; immobile ones get no flux
[ccar, carrierInfo] = carrier_concentrations(EFs, kT, b.Ec, b.Ev, b.Nc, b.Nv, conditions);
velocity = D3RP_surface_carrier_velocity(conditions, side, numel(ccar));
% thermionic-emission contact (D3RP_thermionic_contact_setup.m): the band
% carriers of a Schottky contact get their Richardson velocity, raised by the
% image-force lowering in D3RP_assemble.m
[thermionicVelocity, imageForceCharge, imageForceCoefficient] = D3RP_thermionic_contact_setup(conditions, side, carrierInfo, model);
derived = ~isnan(thermionicVelocity);
velocity(derived) = thermionicVelocity(derived);
for i = 1:Ns
    isCar = model.carrier(i) > 0;
    if isCar
        isMobileCar = model.D_depth(i) > 0;
        if isMobileCar
            bc.c(i) = ccar(model.carrier(i));
            v = velocity(model.carrier(i));
            if isinf(v)
                bc.type(i) = 1;
            else
                bc.type(i) = 2;
                bc.v(i) = v;
            end
        end
        continue
    end
    isMobile = model.D_depth(i) > 0;
    els = find(model.dm(i, :) ~= 0);
    canExchange = isMobile && all(~isnan(mu(els)));
    if canExchange
        lnc = model.lnN(i) - (model.g(i) - model.dm(i, els)*mu(els)' + model.q(i)*EFs)/kT;
        lncDilute(i) = lnc;
        bc.c(i) = exp(min(lnc, 690));
        if useRobin
            bc.type(i) = 2;
            bc.v(i) = conditions.surface_velocity_cm_s;
        else
            bc.type(i) = 1;
        end
    end
end
% site exclusion: the exchanging species fill the limited surface sites with
% lattice-gas statistics (other species on those sites are ignored)
hasSiteExclusion = isfield(model, 'site_exclusion') && ~isempty(model.site_exclusion);
exchanging = (bc.type > 0) & (model.carrier(:) == 0);
if hasSiteExclusion && any(exchanging)
    cExcluded = D3RP_site_exclusion_surface(model.site_exclusion, lncDilute, exchanging);
    bc.c(exchanging) = cExcluded(exchanging);
end
bc.image_force_charge = imageForceCharge.*(bc.type == 2);
bc.image_force_coefficient_eV = imageForceCoefficient;
bc.EFs = EFs;
bc.phi = (EFs - E_ref)/kT;
bc.mu = mu;
bc.EF_free = isEFFree;
if isEFFree
    hasRobin = any(bc.type == 2);
    if hasRobin
        error('conditions.EFs_ref = ''equilibrium'' needs Dirichlet surface exchange (no Robin species or finite carrier surface velocities)')
    end
    % ln c of the exchanging species at EF = 0 (eV scale of the bands)
    isExchanging = (bc.type == 1) & (model.carrier(:) == 0);
    lnc_at_EF0 = -Inf(Ns, 1);
    for i = find(isExchanging)'
        els = find(model.dm(i, :) ~= 0);
        lnc_at_EF0(i) = model.lnN(i) - (model.g(i) - model.dm(i, els)*mu(els)')/kT;
    end
    bc.lnc_at_EF0 = lnc_at_EF0;
    bc.E_ref = E_ref;
end
end
