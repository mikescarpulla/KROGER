function bc = D3RP_surface_bc(model, conditions, defects, side, E_ref)
% Boundary values at one surface ('left' = front, x = 0; 'right' = back, x = L).
% The surface is held at the anneal temperature, an O2 partial pressure
% (setting mu_O, and mu_Ga through the Ga2O3 formation reaction), and a
% pinned surface Fermi level.
%   bc.type(i): 0 = no flux, 1 = Dirichlet (surface equilibrium), 2 = Robin
%   bc.c(i)   : surface-equilibrium concentration (cm^-3)
%   bc.v(i)   : surface exchange velocity (cm/s) for Robin species
%   bc.phi    : electrostatic potential psi/kBT at the surface
% Gauge: the electron electrochemical potential at the surfaces is E_ref
% (the initial bulk Fermi level), so psi = 0 in the initial bulk.
% A species exchanges with the ambient only if it is mobile and every
% element it contains (nonzero dm) has a finite chemical potential at this
% surface; Sn-containing species therefore have no-flux conditions.
kT = conditions.kB*conditions.T_anneal;
b = model.bands;
isLeft = strcmp(side, 'left');
if isLeft
    pO2 = conditions.pO2_left;
    EFs_val = conditions.EFs_left_eV;
else
    pO2 = conditions.pO2_right;
    EFs_val = conditions.EFs_right_eV;
end
[mu_Ga, mu_O] = D3RP_chem_potentials(conditions.T_anneal, pO2, conditions);
mu = NaN(1, defects.num_elements);
iGa = find(strcmp(defects.element_names, 'Ga'));
iO = find(strcmp(defects.element_names, 'O'));
mu(iGa) = mu_Ga;
mu(iO) = mu_O;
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
        isMobileCar = model.D(i) > 0;
        if isMobileCar
            bc.type(i) = 1;
            bc.c(i) = ccar(model.carrier(i));
        end
        continue
    end
    isMobile = model.D(i) > 0;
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
