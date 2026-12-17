function cutoff = D3RP_image_potential_cutoff(conditions)
% d_c (nm) of the image potential: conditions.image_potential_cutoff_nm
% (default 0.2 nm).
% Python twin: pyKROGER/src/pykroger/d3rp/image_potential.py (image_cutoff_nm).
cutoff = 0.2;
if isfield(conditions, 'image_potential_cutoff_nm') && ~isempty(conditions.image_potential_cutoff_nm)
    cutoff = double(conditions.image_potential_cutoff_nm(1));
    if ~(cutoff > 0)
        error('conditions.image_potential_cutoff_nm must be positive')
    end
end
end
