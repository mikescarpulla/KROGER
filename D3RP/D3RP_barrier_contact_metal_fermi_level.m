function metalEF = D3RP_barrier_contact_metal_fermi_level(barrier, bc, kT)
% The metal Fermi level of the barrier's contact without bias (eV): the
% surface Fermi level of the boundary conditions at the contact potential; at
% the right contact D3RP_barrier_frame_energies.m adds kT vR.
% pyKROGER: pykroger.d3rp.barrier.contact_metal_fermi_level
metalEF = bc.EFs - kT*bc.phi;
end
