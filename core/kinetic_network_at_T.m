function model = kinetic_network_at_T(model, defects, conditions, T)
% Re-evaluates every temperature-dependent quantity of a network built by
% kinetic_network (species energies, carrier densities of states, diffusion
% coefficients, thermal velocities, rate constants, detailed-balance
% backward rates) at a new temperature T, without rebuilding its structure.
% The result equals kinetic_network(defects, conditions, T, rxns) for the
% same species and reactions; it is used where T changes continuously
% (KROGER.DK cooling profiles).
kT = conditions.kB*T;
sp = kinetic_species(defects, conditions, T);
if sp.Ns ~= model.Ns
    error('kinetic_network_at_T: the species list changed with temperature')
end
model.bands = sp.bands;
model.g = sp.g;
model.lnN = sp.lnN;
model.D = sp.D;
model.D_axes = sp.D_axes;
model.D_depth = sp.D_depth;
model.vth = sp.vth;
model.car_E = sp.car_E;
rx = model.rx;
e2_4pieps0 = 1.439964548e-7;

%% forward rate constants
lk = zeros(model.R, 1);
isDiff = rx.rcode == 1;
isArr = rx.rcode == 2;
isSRH = rx.rcode == 3;
if any(isDiff)
    i1 = rx.diffpair(isDiff, 1);
    i2 = rx.diffpair(isDiff, 2);
    rc = rx.rc(isDiff);
    Dsum = diffusion_capture_coefficient(model.D_axes(i1, :) + model.D_axes(i2, :));
    fC = ones(numel(rc), 1);
    useC = rx.coul(isDiff) ~= 0;
    if any(useC)
        delta = model.q(i1(useC)).*model.q(i2(useC))*e2_4pieps0./(conditions.eps_r*kT*rc(useC));
        fC(useC) = kinetic_bernoulli(delta);
    end
    fC = max(fC, 1e-300);
    lk(isDiff) = log(4*pi*rc.*Dsum.*fC) - rx.Ea(isDiff)/kT;
end
lk(isArr) = log(rx.k0(isArr)) - rx.Ea(isArr)/kT;
if any(isSRH)
    lk(isSRH) = log(rx.k0(isSRH).*model.vth(rx.jb(isSRH))) - rx.Ea(isSRH)/kT;
end
rx.lkf = lk;

%% backward rate constants
dG = rx.Mb*model.g - rx.Mf*model.g;
useDG = ~isnan(rx.dG_override(:));
dG(useDG) = rx.dG_override(useDG);
rx.lkb = rx.lkf + rx.Mf*model.lnN - rx.Mb*model.lnN + dG/kT;
isEb = rx.kbcode == 1;
if any(isEb)
    Eb = rx.Mf(isEb, :)*model.g - rx.Mb(isEb, :)*model.g;
    rx.lkb(isEb) = log(rx.kb_k0(isEb)) - Eb/kT;
end

%% mediated diffusion-limited reactions depend on the D ratios
rx = kinetic_mediated_reactions(rx, model.med, model.D, rx.S, model.Ns);
model.rx = rx;
end
