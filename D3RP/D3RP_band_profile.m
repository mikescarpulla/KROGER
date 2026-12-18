function profile = D3RP_band_profile(model, conditions, mesh)
% Position-dependent bands of a layered wafer at the nodes of the mesh, or
% [] when the layers give no bands (D3RP_layer_band_inputs.m).
% A node inside a layer takes the layer's values at its depth; the node on
% an interface takes the values of the front layer, so the step of an
% abrupt heterojunction sits inside the first face of the back layer (width
% conditions.mesh_h0_nm).  The permittivity of a face is that of the layer
% it lies in.  In the chemical potential of species i,
%   eta_i = g_i + dg_i(x) + kBT*[ln(c_i/(N_i*exp(dlnN_i(x)))) + delta_i] + q_i*psi,
% so s_i = dg_i/kBT - dlnN_i enters the Scharfetter-Gummel driving force and
% the backward rate of every reaction (D3RP_assemble.m).
% Returns a struct with node_layer (1 x J), dEc, dEv, lnNc_ratio,
% lnNv_ratio (1 x J, offsets against the material), eps_r_node (1 x J),
% eps_r_face (1 x J-1), shift_g (Ns x J, eV), shift_lnN (Ns x J) and
% interface_faces (the faces across a layer interface) with
% interface_face_boundaries (the boundary of each, the number of layers in
% front of it).  With the image
% potential (conditions.image_potential_flag, D3RP_image_potential_shift.m)
% the profile exists also without layer bands (flat bands), image_g
% (Ns x J, eV) holds the image energies and shift_g includes them.
% Layer databases (D3RP_layer_database_resolve.m): the profile always
% exists and holds species_absent (Ns x J), database_shift_g and
% database_shift_lnN (Ns x J, included in shift_g and shift_lnN),
% D_depth_node (Ns x J) and rxn_active (R x J).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (band_profile).
profile = local_layer_band_profile(model, conditions, mesh);
hasDatabases = isfield(model, 'layer_species') && ~isempty(model.layer_species);
if ~hasDatabases
    return
end
layer_info = D3RP_layers(conditions);
x = mesh.x(:)';
J = numel(x);
if isempty(profile)
    profile.dEc = zeros(1, J);
    profile.dEv = zeros(1, J);
    profile.lnNc_ratio = zeros(1, J);
    profile.lnNv_ratio = zeros(1, J);
    profile.eps_r_node = double(conditions.eps_r)*ones(1, J);
    profile.eps_r_face = double(conditions.eps_r)*ones(1, J - 1);
    profile.shift_g = zeros(model.Ns, J);
    profile.shift_lnN = zeros(model.Ns, J);
    profile.interface_faces = zeros(1, 0);
    profile.interface_face_boundaries = zeros(1, 0);
    profile.symmetric = isfield(mesh, 'symmetric') && mesh.symmetric;
end
% the layer of each node (the node on an interface belongs to the front layer)
interfaces = layer_info.interfaces_cm;
tolerance = 1e-9*interfaces(end);
node_layer = zeros(1, J);
for j = 1:J
    k = find(x(j) <= interfaces(2:end) + tolerance, 1);
    if isempty(k)
        k = layer_info.count;
    end
    node_layer(j) = k;
end
profile.node_layer = node_layer;
values = D3RP_layer_database_node_values(model, node_layer);
profile.species_absent = values.species_absent;
profile.database_shift_g = values.shift_g;
profile.database_shift_lnN = values.shift_lnN;
profile.shift_g = profile.shift_g + values.shift_g;
profile.shift_lnN = profile.shift_lnN + values.shift_lnN;
profile.D_depth_node = values.D_depth;
profile.rxn_active = values.rxn_active;
end


function profile = local_layer_band_profile(model, conditions, mesh)
% the bands of the layers and the image potential ([] without either)
profile = [];
inputs = D3RP_layer_band_inputs(conditions);
symmetric = isfield(mesh, 'symmetric') && mesh.symmetric;
image_g = D3RP_image_potential_shift(model, conditions, mesh.x, symmetric);
if isempty(inputs)
    if isempty(image_g)
        return
    end
    J = numel(mesh.x);
    profile.dEc = zeros(1, J);
    profile.dEv = zeros(1, J);
    profile.lnNc_ratio = zeros(1, J);
    profile.lnNv_ratio = zeros(1, J);
    profile.eps_r_node = double(conditions.eps_r)*ones(1, J);
    profile.node_layer = ones(1, J);
    profile.eps_r_face = double(conditions.eps_r)*ones(1, J - 1);
    profile.shift_g = image_g;
    profile.shift_lnN = zeros(model.Ns, J);
    profile.interface_faces = zeros(1, 0);
    profile.interface_face_boundaries = zeros(1, 0);
    profile.symmetric = symmetric;
    profile.image_g = image_g;
    return
end
if symmetric
    error('position-dependent bands (conditions.layers band fields) need both faces (symmetry_flag Off)')
end
layer_info = D3RP_layers(conditions);
x = mesh.x(:)';
J = numel(x);
interfaces = layer_info.interfaces_cm;
tolerance = 1e-9*interfaces(end);
node_layer = zeros(1, J);
profile.dEc = zeros(1, J);
profile.dEv = zeros(1, J);
profile.lnNc_ratio = zeros(1, J);
profile.lnNv_ratio = zeros(1, J);
profile.eps_r_node = zeros(1, J);
for j = 1:J
    k = find(x(j) <= interfaces(2:end) + tolerance, 1);
    if isempty(k)
        k = layer_info.count;
    end
    node_layer(j) = k;
    fraction = (x(j) - interfaces(k))/layer_info.thickness_cm(k);
    [profile.dEc(j), profile.dEv(j), profile.lnNc_ratio(j), profile.lnNv_ratio(j), profile.eps_r_node(j)] = D3RP_layer_band_values(inputs, k, fraction);
end
profile.node_layer = node_layer;
middle = 0.5*(x(1:J-1) + x(2:J));
face_layer = zeros(1, J - 1);
profile.eps_r_face = zeros(1, J - 1);
for f = 1:J-1
    k = find(middle(f) < interfaces(2:end), 1);
    if isempty(k)
        k = layer_info.count;
    end
    face_layer(f) = k;
    fraction = (middle(f) - interfaces(k))/layer_info.thickness_cm(k);
    [~, ~, ~, ~, profile.eps_r_face(f)] = D3RP_layer_band_values(inputs, k, fraction);
end
[profile.shift_g, profile.shift_lnN] = D3RP_species_shifts(model, conditions, profile.dEc, profile.dEv, profile.lnNc_ratio, profile.lnNv_ratio);
profile.interface_faces = find(node_layer(1:J-1) ~= face_layer);
% the boundary of each such face: the number of layers in front of it (the
% face lies in the back layer)
profile.interface_face_boundaries = face_layer(profile.interface_faces) - 1;
profile.symmetric = symmetric;
if ~isempty(image_g)
    profile.image_g = image_g;
    profile.shift_g = profile.shift_g + image_g;
end
end
