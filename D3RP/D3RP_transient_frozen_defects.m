function sol = D3RP_transient_frozen_defects(model, conditions, defects, mesh, bcL, bcR, Y0, drives)
% D3RP_transient.m, with the reduced drift-diffusion-Poisson (DDP) solve of a
% run whose defects are all frozen (pyKROGER: d3rp.reduced_solver).
% When conditions.frozen_processes leaves no defect able to move (D = 0 for
% every species that is not an electronic carrier) and no reaction that
% involves a defect (capture and emission and defect reactions frozen, or
% the reactions frozen in the rxns database), each defect keeps its starting
% concentration at every node: its rows of the full system only say
% c(t) = c(0).  The reduced solve drops them.  The unknowns per node are the
% potential and the electronic carriers only, and the defects enter
% Poisson's equation as a fixed charge q_defects'*c_defects(x), added to
% mesh.fixed_charge.  The same time integrator (D3RP_transient.m) runs on
% the smaller system (D3RP_reduce_model.m); the solution is then expanded
% back to every species (the defects at their starting values, their
% fluxes zero), so the result is that of the full run with every output in
% place.  The reduced solve equals the full one to the Newton tolerance.
% Not used (the full engine runs, with the reason printed) in the cases
% of D3RP_reduced_solver_reason.m; conditions.frozen_processes.reduced_solver
% = false keeps every species in the solve.
if nargin < 8
    drives = struct('bias', [], 'light', [], 'vR0', 0);
end
interface = [];
if isfield(drives, 'interface')
    interface = drives.interface;
end
reason = D3RP_reduced_solver_reason(model, conditions, mesh, interface);
if ~isempty(reason)
    if ~strcmp(reason, 'not requested')
        fprintf('Reduced drift-diffusion-Poisson solve not used (%s): every species is solved\n', reason);
    end
    sol = D3RP_transient(model, conditions, defects, mesh, bcL, bcR, Y0, drives);
    return
end
Ns = model.Ns;
keep = find(model.carrier(:) > 0);
frozen = find(model.carrier(:) == 0);
c0 = conditions.solver.c_shift;
% the defects as the full solve holds them: w = ln(c + c0), c = exp(w) - c0
frozenW = log(exp(Y0(1 + frozen, :)) + c0);
frozenC = max(exp(frozenW) - c0, 0);
defectCharge = model.q(frozen)'*frozenC;
reducedMesh = mesh;
if isfield(mesh, 'fixed_charge')
    reducedMesh.fixed_charge = mesh.fixed_charge + defectCharge;
else
    reducedMesh.fixed_charge = defectCharge;
end
reducedModel = D3RP_reduce_model(model, keep);
reducedLeft = local_reduce_surface(bcL, keep);
reducedRight = local_reduce_surface(bcR, keep);
fprintf('Reduced drift-diffusion-Poisson solve: %d carriers and the potential per node; %d frozen defect species as fixed charge\n', numel(keep), numel(frozen));
Y0Reduced = [Y0(1, :); Y0(1 + keep, :)];
sol = D3RP_transient(reducedModel, conditions, defects, reducedMesh, reducedLeft, reducedRight, Y0Reduced, drives);

% back to every species
J = mesh.J;
nv = Ns + 1;
for k = 1:numel(sol.Yc)
    if ~isempty(sol.Yc{k})
        sol.Yc{k} = local_expand_unknowns(sol.Yc{k}, keep, frozen, frozenW, nv, J);
    end
end
sol.mesh_final = mesh;
fields = {'J_species_left', 'J_species_right', 'flux_left', 'flux_right', 'transferred_left', 'transferred_right'};
for k = 1:numel(fields)
    values = sol.currents.(fields{k});
    expanded = zeros(size(values, 1), Ns);
    expanded(:, keep) = values;
    sol.currents.(fields{k}) = expanded;
end
for k = 1:numel(sol.J_faces)
    faces = sol.J_faces{k};
    if isempty(faces)
        continue
    end
    fill = 0;
    if all(isnan(faces.J_species(:)))
        fill = NaN;
    end
    expanded = fill*ones(Ns, size(faces.J_species, 2));
    expanded(keep, :) = faces.J_species;
    faces.J_species = expanded;
    if isfield(faces, 'flux')
        expanded = fill*ones(Ns, size(faces.flux, 2));
        expanded(keep, :) = faces.flux;
        faces.flux = expanded;
    end
    sol.J_faces{k} = faces;
end
sol.reduced_solver = struct('carriers', {model.names(keep)'}, 'fixed_defects', {model.names(frozen)'});
end

function reduced = local_reduce_surface(bc, keep)
reduced = bc;
fields = {'type', 'c', 'v', 'image_force_charge', 'lnc_at_EF0'};
for k = 1:numel(fields)
    if isfield(bc, fields{k})
        value = bc.(fields{k});
        reduced.(fields{k}) = value(keep);
    end
end
end

function y = local_expand_unknowns(yReduced, keep, frozen, frozenW, nv, J)
% the full unknown vector from a reduced one: the frozen species at their
% starting shifted-log values frozenW
nvReduced = numel(keep) + 1;
YReduced = reshape(yReduced(1:nvReduced*J), nvReduced, J);
Y = zeros(nv, J);
Y(1, :) = YReduced(1, :);
Y(1 + keep, :) = YReduced(2:end, :);
Y(1 + frozen, :) = frozenW;
y = [Y(:); yReduced(nvReduced*J + 1:end)];
end
