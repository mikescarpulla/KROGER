function db = defects_db_finalize(db)
% Fills in the counts so a database built with defects_db_new /
% defects_db_add_defect is a complete KROGER database in the current
% naming (cs_indices_lo/hi, cs_tot_prefactor, cs_Do, cs_Emigration, ...).
% No alias fields are written: every quantity exists once.
db.num_cs = numel(db.cs_q);
db.num_defects = numel(db.defect_names);
db.num_elements = numel(db.element_names);
db.defect_num_cs_per = db.cs_indices_hi - db.cs_indices_lo + 1;
db.cs_ID = zeros(db.num_cs, 1);
for k = 1:db.num_defects
    db.cs_ID(db.cs_indices_lo(k):db.cs_indices_hi(k)) = k;
end
end
