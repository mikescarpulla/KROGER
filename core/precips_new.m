function p = precips_new(name)
% Definition of one precipitate (cluster) type with default values.  A
% precipitate of size N holds N units of composition unit_element_names /
% unit_element_counts (e.g. N Te atoms for elemental Te precipitates in
% CdTe).  Several types are held as a struct array precips(1..P); each entry
% is one definition and nothing calculated is stored in it.
%
% Free energy of a size-N precipitate in the KROGER energy reference
% (the same reference as the element chemical potentials mu):
%   G(N) = N*g_unit(T) + gamma*A1*N^(2/3) + E_extra(N)
%   A1 = (36*pi)^(1/3)*Omega^(2/3)   (surface area of one unit volume sphere)
% With gamma = [] (default) gamma*A1 is set equal to the excess free energy
% of the neutral growth monomer over the bulk phase, g_monomer - g_unit, so
% the capillary expression extrapolates to N = 1 consistently with the
% defect database (a macroscopic gamma used down to N = 2 can make dimers
% far more stable than the monomers they are made of).  E_extra corrects
% individual small sizes if their energies are known.
% g_unit(T) is the chemical potential of the unit in the bulk precipitate
% phase (eV per unit, e.g. mu_Te of solid/liquid Te from the thermochemistry
% functions), so a large precipitate is in equilibrium with the defects when
% the matrix chemical potential of the unit equals g_unit: the solubility
% limit follows from the defect database without a separate input.
%
% Monomers are the chargestates in attach_names (a defect name means all
% of its chargestates).  A chargestate whose dm equals +unit grows a
% precipitate (N -> N+1, e.g. Te_i), one whose dm equals -unit shrinks it
% (N -> N-1, e.g. V_Te).  The charge of the monomer is released as band
% carriers (holes for q > 0, electrons for q < 0); precipitates are neutral.
% Two growth monomers nucleate a size-2 precipitate.
%
% Capture rate of monomer i by one size-N precipitate (Brailsford-Bullough
% sink strength in the effective medium of all sinks):
%   kf = 4*pi*rho_N*D_i*(1 + rho_N*k)*exp(-Ea_i/kBT),  rho_N = r_N + capture_r0
%   k^2 = sum over sizes 4*pi*rho_N*C_N*(1 + rho_N*k) + k^2 of other sinks
% Detachment (emission) rates follow from detailed balance with G(N).
% Sizes 2..N_explicit are explicit; larger sizes up to N_max are grouped
% in cells of width ~(bin_ratio - 1)*N, one variable per cell, coupled by
% an exponential-fitting (Scharfetter-Gummel) flux (precips_setup, precips_rates).
if nargin < 1
    name = 'precipitate';
end
p = struct();
p.name = name;
p.unit_element_names = {};
p.unit_element_counts = [];
p.Omega = [];                  % volume per unit in the precipitate (cm^3)
p.gamma = [];                  % interface free energy (J/m^2); [] = set by the monomer (see above)
p.g_unit_T = [];               % table of g_unit vs T (K) ...
p.g_unit = [];                 % ... (eV per unit, KROGER mu reference)
p.g_unit_function = '';        % or the name of a function g = f(T) (eV per unit)
p.attach_names = {};           % defects or chargestates that attach
p.attach_Ea = [];              % extra attachment barrier per entry of attach_names (eV), default 0
p.capture_r0 = 3e-8;           % capture distance added to the precipitate radius (cm)
p.nucleation_radius = [];      % monomer-monomer reaction radius (cm); default 2*r_1 + capture_r0
p.N_explicit = 50;             % sizes 2..N_explicit are explicit variables
p.N_max = 1e8;                 % largest size represented
p.bin_ratio = 1.25;            % bin width ~ (bin_ratio - 1)*N above N_explicit
p.E_extra = [];                % optional extra free energy (eV) of sizes 2..numel(E_extra)+1
p.N_sites = [];                % reference density for precipitate concentrations (cm^-3); default 1/Omega
end
