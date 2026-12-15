function names = D3RP_problem_solvers()
% Solver names a problem file may give (problem.solver): every stage is a
% KROGER.D3RP1D_TD run; '1D.TR' and '1D.TD' (solver_names.m) also have the
% checker confirm that each stage's drive is constant or changes;
% 'D3RP1D_TD' is the name of earlier files.
% pyKROGER: pykroger.d3rp.problem.PROBLEM_SOLVERS
names = {'D3RP1D_TD', '1D.TR', '1D.TD'};
end
