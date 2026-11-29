function diffusion = diffusion_coefficients(defects, conditions, T)
% Diffusion coefficients of every chargestate of the defect database at T (K):
%   diffusion.D_reference  cs_Do*exp(-cs_Emigration/kBT): D along the
%                          chargestate's reference direction (num_cs x 1)
%   diffusion.D_axes       principal values of the diffusion tensor along
%                          e1, e2, e3 of the crystal frame (num_cs x 3)
%   diffusion.D_capture    diffusivity of 3D diffusion-limited capture
%                          (core/diffusion_capture_coefficient.m), used by
%                          the reaction and precipitate rates (num_cs x 1)
%   diffusion.D_depth      n'*D*n along the depth direction n of a 1D
%                          simulation (KROGER.D3RP1D), the diffusivity of the
%                          flux normal to the wafer surface (num_cs x 1)
%
% conditions.diffusion_anisotropy_flag
%   'Off' (default): every tensor is isotropic, D = D_reference everywhere
%   'On' : the database gives the shape of each tensor in the crystal frame
%          (core/crystal_direction_vector.m: e1 = a*, e2 = b, e3 = c for
%          monoclinic beta-Ga2O3), as relative Arrhenius factors
%            s_i(T) = cs_D_axes_prefactor(i)*exp(-cs_D_axes_Eact(i)/kBT)
%          and the scale from the measured or assumed D_reference along
%          cs_D_reference_direction (n_ref, '[uvw]' or '(hkl)'):
%            D_axes = D_reference*s/(n_ref.^2*s')
%          Only ratios of computed diffusivities enter, so a DFT
%          self-diffusivity (defect concentration from formation enthalpies
%          times the hop-network diffusivity) can supply s: the concentration
%          cancels.  Off-diagonal elements in the crystal frame are not
%          included.  Needs conditions.lattice_constants_A and
%          lattice_angles_deg, and conditions.depth_direction for D_depth
%          (empty: D_depth = D_capture).
kT = conditions.kB*T;
ncs = defects.num_cs;
D_reference = defects.cs_Do.*exp(-defects.cs_Emigration/kT);
D_reference = D_reference(:);
diffusion = struct();
diffusion.D_reference = D_reference;
diffusion.D_axes = repmat(D_reference, 1, 3);
diffusion.D_capture = D_reference;
diffusion.D_depth = D_reference;
isOn = isfield(conditions, 'diffusion_anisotropy_flag') && strcmp(conditions.diffusion_anisotropy_flag, 'On');
if ~isOn
    return
end
hasShape = isfield(defects, 'cs_D_axes_prefactor') && isfield(defects, 'cs_D_axes_Eact');
if ~hasShape
    return
end
prefactor = defects.cs_D_axes_prefactor;
Eact = defects.cs_D_axes_Eact;
shape = prefactor.*exp(-Eact/kT);
isIsotropic = all(prefactor == prefactor(:, 1), 2) & all(Eact == Eact(:, 1), 2);
isMobile = D_reference > 0;
isAnisotropic = ~isIsotropic & isMobile;
if ~any(isAnisotropic)
    return
end
hasLattice = isfield(conditions, 'lattice_constants_A') && isfield(conditions, 'lattice_angles_deg');
if ~hasLattice
    error('diffusion_coefficients: anisotropic diffusion needs conditions.lattice_constants_A and conditions.lattice_angles_deg')
end
depth_vector = [];
hasDepth = isfield(conditions, 'depth_direction') && ~isempty(conditions.depth_direction);
if hasDepth
    depth_vector = crystal_direction_vector(conditions.depth_direction, conditions.lattice_constants_A, conditions.lattice_angles_deg);
end

% reference directions, converted once per distinct string
reference_names = defects.cs_D_reference_direction(:);
[unique_names, ~, which_name] = unique(reference_names);
unique_vectors = NaN(numel(unique_names), 3);
for k = 1:numel(unique_names)
    hasName = ~isempty(strtrim(unique_names{k}));
    if hasName
        unique_vectors(k, :) = crystal_direction_vector(unique_names{k}, conditions.lattice_constants_A, conditions.lattice_angles_deg);
    end
end

for k = find(isAnisotropic(:))'
    n_ref = unique_vectors(which_name(k), :);
    noReference = any(isnan(n_ref));
    if noReference
        error('diffusion_coefficients: %s has an anisotropic diffusion tensor but no cs_D_reference_direction', defects.cs_names{k})
    end
    shape_k = shape(k, :);
    D_axes = D_reference(k)*shape_k/sum(n_ref.^2.*shape_k);
    diffusion.D_axes(k, :) = D_axes;
    diffusion.D_capture(k) = diffusion_capture_coefficient(D_axes);
    if hasDepth
        diffusion.D_depth(k) = sum(depth_vector.^2.*D_axes);
    else
        diffusion.D_depth(k) = diffusion.D_capture(k);
    end
end
end
