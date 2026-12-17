function bc = D3RP_contact_surface_bc(model, conditions, defects, side, E_ref, EF_bulk)
% The surface conditions of one contact: D3RP_surface_bc.m with the bands of
% the contact node (D3RP_contact_model.m) and the image potential at that
% contact (D3RP_image_potential_contact_bc.m).
% Python twin: pyKROGER/src/pykroger/d3rp/layer_bands.py (contact_surface_bc).
bc = D3RP_surface_bc(D3RP_contact_model(model, conditions, side), conditions, defects, side, E_ref, EF_bulk);
bc = D3RP_image_potential_contact_bc(bc, model, conditions, side);
end
