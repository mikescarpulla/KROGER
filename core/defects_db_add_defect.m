function db = defects_db_add_defect(db, src, new_name, src_name, q_list, opt)
% Appends one defect (all requested charge states) to a D3RP database.
%   db       : database being built (from defects_db_new)
%   src      : source KROGER database (from defects_db_load)
%   new_name : name used in the D3RP database, e.g. 'V_{Ga1,ib}'
%   src_name : name of the defect in src whose data are copied, e.g. 'V_{GaI,ib}'
%   q_list   : charge states to include, e.g. [1 0 -1 -2 -3]
%   opt      : optional struct with fields
%     .Eform_offset   added to every copied formation energy (eV); a nonzero
%                     offset marks the chargestates as placeholders
%     .ph_q, .ph_Eform  explicit (placeholder) formation energies for charge
%                     states missing from src (or to override src values)
%     .degen_elec_q, .degen_elec_val  electronic degeneracy overrides
%     .D0, .Em        diffusion prefactor (cm2/s) and migration energy (eV);
%                     scalar or one entry per element of q_list.  They give
%                     D along .D_reference_direction
%     .D_reference_direction  '[uvw]' or '(hkl)' (core/crystal_direction_vector.m);
%                     needed only for an anisotropic tensor
%     .D_axes_prefactor, .D_axes_Eact  shape of the diffusion tensor: relative
%                     Arrhenius factors of its principal values along e1, e2,
%                     e3 (a*, b, c for beta-Ga2O3), 1 x 3 or one row per
%                     element of q_list (default [1 1 1] and [0 0 0]:
%                     isotropic); used with diffusion_anisotropy_flag = 'On'
%                     (core/diffusion_coefficients.m)
%     .vibrational_entropy  formation vibrational entropy vs T
%                     (core/defect_vibrational_TdS.m): an n x 2 table
%                     [T (K), dS_vib (kB)] for every chargestate, or a cell
%                     with one table (or []) per element of q_list; default
%                     none (the per-atom estimate)
%     .is_complex, .constituents = {'A','B'}   complex of defects A and B
%     .relax_parent   this defect is a relaxed configuration of relax_parent
%                     (the relaxation barrier is a reaction property and
%                     lives in the rxns database)
%     .mediator       name of the chargestate or defect that mediates the
%                     diffusion of this defect (all its chargestates), used
%                     only with conditions.mediated_diffusion_flag = 'On'
%     .placeholder_all  flag all chargestates of this defect as placeholders
%     .note           free text kept in defect_notes
if nargin < 6
    opt = struct();
end
offset = local_opt(opt, 'Eform_offset', 0);
ph_q = local_opt(opt, 'ph_q', []);
ph_E = local_opt(opt, 'ph_Eform', []);
dg_q = local_opt(opt, 'degen_elec_q', []);
dg_v = local_opt(opt, 'degen_elec_val', []);
D0 = local_opt(opt, 'D0', 1e-3);
Em = local_opt(opt, 'Em', 1.5);
D_reference_direction = local_opt(opt, 'D_reference_direction', '');
D_axes_prefactor = local_opt(opt, 'D_axes_prefactor', [1 1 1]);
D_axes_Eact = local_opt(opt, 'D_axes_Eact', [0 0 0]);
vibrational_entropy = local_opt(opt, 'vibrational_entropy', []);
isComplex = local_opt(opt, 'is_complex', false);
cons = local_opt(opt, 'constituents', {'', ''});
rparent = local_opt(opt, 'relax_parent', '');
medName = local_opt(opt, 'mediator', '');
phAll = local_opt(opt, 'placeholder_all', false);
note = local_opt(opt, 'note', '');

isrc = find(strcmp(src.defect_names, src_name));
noSrc = isempty(isrc);
if noSrc
    error('defects_db_add_defect: %s not found in source database', src_name)
end
isrc = isrc(1);
cs_src = src.cs_indices_lo(isrc):src.cs_indices_hi(isrc);
ref_cs = cs_src(1);

nq = numel(q_list);
isScalarD = numel(D0) == 1;
if isScalarD
    D0 = D0*ones(1, nq);
end
isScalarE = numel(Em) == 1;
if isScalarE
    Em = Em*ones(1, nq);
end
isOneRowP = size(D_axes_prefactor, 1) == 1;
if isOneRowP
    D_axes_prefactor = repmat(D_axes_prefactor, nq, 1);
end
isOneRowE = size(D_axes_Eact, 1) == 1;
if isOneRowE
    D_axes_Eact = repmat(D_axes_Eact, nq, 1);
end
isOneTable = ~iscell(vibrational_entropy);
if isOneTable
    vibrational_entropy = repmat({vibrational_entropy}, 1, nq);
end
badTables = numel(vibrational_entropy) ~= nq;
if badTables
    error('defects_db_add_defect: vibrational_entropy of %s needs one table per charge state', new_name)
end
badShape = any(D_axes_prefactor(:) <= 0);
if badShape
    error('defects_db_add_defect: D_axes_prefactor of %s must be positive', new_name)
end

idef = numel(db.defect_names) + 1;
lo = numel(db.cs_q) + 1;
for kq = 1:nq
    q = q_list(kq);
    kph = find(ph_q == q);
    ksrc = cs_src(src.cs_q(cs_src) == q);
    usePh = ~isempty(kph);
    useSrc = ~isempty(ksrc);
    if usePh
        E = ph_E(kph(1));
        isPh = true;
        kcopy = ref_cs;
        srcName = 'placeholder';
    elseif useSrc
        kcopy = ksrc(1);
        E = src.cs_Eform(kcopy) + offset;
        isPh = (offset ~= 0) || phAll;
        srcName = src.cs_names{kcopy};
    else
        error('defects_db_add_defect: charge %d of %s is neither in the source nor given as a placeholder', q, new_name)
    end
    ge = src.cs_degen_factor_elec(kcopy);
    gc = src.cs_degen_factor_config(kcopy);
    sitepf = src.cs_site_prefactor(kcopy);
    kdg = find(dg_q == q);
    hasDg = ~isempty(kdg);
    if hasDg
        ge = dg_v(kdg(1));
    end
    isZero = q == 0;
    if isZero
        qstr = '^{0}';
    else
        qstr = sprintf('^{%+d}', q);
    end
    db.cs_names{end+1, 1} = [new_name qstr];
    db.cs_source_names{end+1, 1} = srcName;
    db.cs_q(end+1, 1) = q;
    db.cs_Eform(end+1, 1) = E;
    db.cs_dm(end+1, :) = src.cs_dm(kcopy, :);
    db.cs_num_each_site(end+1, :) = src.cs_num_each_site(kcopy, :);
    db.cs_degen_factor_elec(end+1, 1) = ge;
    db.cs_degen_factor_config(end+1, 1) = gc;
    db.cs_site_prefactor(end+1, 1) = sitepf;
    db.cs_tot_prefactor(end+1, 1) = ge*gc*sitepf;
    db.cs_Do(end+1, 1) = D0(kq);
    db.cs_Emigration(end+1, 1) = Em(kq);
    db.cs_D_reference_direction{end+1, 1} = D_reference_direction;
    db.cs_D_axes_prefactor(end+1, :) = D_axes_prefactor(kq, :);
    db.cs_D_axes_Eact(end+1, :) = D_axes_Eact(kq, :);
    db.cs_formation_vibrational_entropy{end+1, 1} = defects_db_check_vibrational_entropy(vibrational_entropy{kq}, [new_name qstr]);
    db.cs_diffusion_mediator_name{end+1, 1} = medName;
    db.cs_is_placeholder(end+1, 1) = isPh;
end
hi = numel(db.cs_q);
db.defect_names{idef, 1} = new_name;
db.defect_source_names{idef, 1} = src_name;
db.cs_indices_lo(idef, 1) = lo;
db.cs_indices_hi(idef, 1) = hi;
db.defect_is_complex(idef, 1) = logical(isComplex);
db.defect_constituents(idef, :) = cons;
db.defect_relax_parent{idef, 1} = rparent;
db.defect_notes{idef, 1} = note;
end


function v = local_opt(opt, name, dflt)
hasIt = isfield(opt, name);
if hasIt
    v = opt.(name);
else
    v = dflt;
end
end
