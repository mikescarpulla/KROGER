function generation = D3RP_light_cell_generation(conditions, mesh, t)
% Electron-hole pairs generated per unit area in each control volume at time
% t (cm^-2 s^-1, 1 x J).  See D3RP_light_settings.m.
x = mesh.x(:)';
hasFunction = isfield(conditions, 'generation_function');
if hasFunction
    fun = conditions.generation_function;
    if ischar(fun)
        fun = str2func(fun);
    end
    generation = reshape(fun(x, t, conditions), 1, []).*mesh.V;
    return
end
reflectance = 0;
if isfield(conditions, 'light_reflectance')
    reflectance = conditions.light_reflectance;
end
flux = conditions.light_photon_flux_cm2_s*(1 - reflectance)*D3RP_light_factor(conditions, t);
alpha = conditions.light_absorption_cm;
edges = [x(1), 0.5*(x(2:end) + x(1:end-1)), x(end)];
fromLeft = ~isfield(conditions, 'light_side') || strcmp(conditions.light_side, 'left');
if fromLeft
    transmitted = exp(-alpha*(edges - x(1)));
    generation = flux*(transmitted(1:end-1) - transmitted(2:end));
else
    transmitted = exp(-alpha*(x(end) - edges));
    generation = flux*(transmitted(2:end) - transmitted(1:end-1));
end
end
