function [freq, Modes, K, M] = Modal_Solve(Nodes, IEN, Type, Vref, Geometry, Mat_Prop, fixedNodes)
% Assemble K, M, clamp all 6 DOFs of fixedNodes ([] = free-free), solve K phi = lam M phi.
% freq in Hz (ascending), Modes = full-size mode shapes (zeros at fixed DOFs).

  [ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);
  [Ke_Total, Me_Total]  = Element_Matrices(Nodes,IEN,Type,Vref,Geometry,Mat_Prop);

  K = Assembly_Truss(Ke_Total,Type,ndof,LM,nel,neq);
  M = Assembly_Truss(Me_Total,Type,ndof,LM,nel,neq);

  fixed = [];
  for n = fixedNodes
    fixed = [fixed, ndof*n-5:ndof*n];
  end
  free = setdiff(1:neq, fixed);

  [Phi,Lam] = eig(K(free,free), M(free,free));
  [lam,idx] = sort(real(diag(Lam)));
  freq = sqrt(abs(lam))/(2*pi);

  Modes = zeros(neq, numel(free));
  Modes(free,:) = Phi(:,idx);

end
