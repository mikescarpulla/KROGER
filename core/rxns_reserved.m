function names = rxns_reserved(conditions)
% Names of the electronic carriers (core/carrier_list.m, in the order of
% conditions.carrier_names).  They are not in the defect database; their
% index code in the rxns database is code = -(position in this list).
cl = carrier_list(0, 0, 1, 1, conditions);
names = cl.names';
end
