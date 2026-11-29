function D3RP_report_diffusion(model, defects, conditions, T)
% Prints how diffusion enters a KROGER.D3RP1D run at T (K): isotropic, or
% the depth direction and, for each defect family with an anisotropic
% diffusion tensor (core/diffusion_coefficients.m), its principal values,
% the diffusivity of the flux along the depth, its ratio to the database D
% along the reference direction, and the 3D capture diffusivity used in the
% reaction rates.
isOn = isfield(conditions, 'diffusion_anisotropy_flag') && strcmp(conditions.diffusion_anisotropy_flag, 'On');
if ~isOn
    fprintf('Diffusion: isotropic tensors (diffusion_anisotropy_flag Off)\n');
    return
end
n = crystal_direction_vector(conditions.depth_direction, conditions.lattice_constants_A, conditions.lattice_angles_deg);
fprintf('Diffusion along the depth direction %s = (%.4f, %.4f, %.4f) in the crystal frame (a*, b, c)\n', conditions.depth_direction, n(1), n(2), n(3));
diffusion = diffusion_coefficients(defects, conditions, T);
for f = 1:numel(model.fam_names)
    members = model.fam_members{f};
    for i = members(:)'
        k = model.code(i);
        isMobile = diffusion.D_reference(k) > 0;
        isAnisotropic = any(model.D_axes(i, :) ~= model.D_axes(i, 1));
        if isMobile && isAnisotropic
            ratio = model.D_depth(i)/diffusion.D_reference(k);
            fprintf('  %-24s D(a*, b, c) %.2e %.2e %.2e, depth %.2e (%.3g x D along %s), capture %.2e cm^2/s\n', model.names{i}, model.D_axes(i, 1), model.D_axes(i, 2), model.D_axes(i, 3), model.D_depth(i), ratio, defects.cs_D_reference_direction{k}, model.D(i));
            break
        end
    end
end
end
