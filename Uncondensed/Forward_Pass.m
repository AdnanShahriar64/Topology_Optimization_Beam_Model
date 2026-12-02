function [lam, Phi, K, M, Nodes, IEN, Type, Vref, LM, dX] = Forward_Pass(Corners, R, nArc, nStr, grpS, grpA, Mat_Prop, nModes)
% Corners -> FE model -> lowest nModes eigenvalues and M-normalized mode shapes.
% Works in real coordinates (no scaling).
%
% Corners : [id x y z], tube ends + corners (lines only)
% R       : bend radius
% nArc    : elements per bend
% nStr    : elements per straight segment
% grpS    : section group of straights
% grpA    : section group of bends
% Mat_Prop: .MoE .PoRat .rho
% nModes  : number of eigenpairs to return
%
% lam     : nModes x 1, lambda = omega^2 = (2 pi f)^2
% Phi     : neq x nModes, full-size modes (0 at clamped DOFs), Phi'*M*Phi = I
% K, M    : full global stiffness and mass (before BC)
% Nodes, IEN, Type, Vref, LM : FE model
% dX      : (3*nn) x (3*nc) d(node coords)/d(corner coords)

  %% ---------------- Geometry: corners -> FE nodes + Jacobian ----------------
  [Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);

  [ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);

  %% ---------------- Element matrices and assembly ----------------
  [Ke_Total, Me_Total] = Element_Matrices(Nodes,IEN,Type,Vref,Mat_Prop);

  K = Assembly_Truss(Ke_Total,Type,ndof,LM,nel,neq);
  M = Assembly_Truss(Me_Total,Type,ndof,LM,nel,neq);

  %% ---------------- Boundary conditions: both end nodes clamped ----------------
  nS = IEN(1,1);
  nE = IEN(2,end);
  fixed = [ndof*nS-5:ndof*nS, ndof*nE-5:ndof*nE];
  free  = setdiff(1:neq, fixed);

  Kf = K(free,free);
  Mf = M(free,free);

  %% ---------------- Eigenvalue problem ----------------
  [V, Lam] = eig(Kf, Mf);
  [lamAll, idx] = sort(real(diag(Lam)));
  V = V(:,idx);

  lam = lamAll(1:nModes);

  %% ---------------- Full-size, M-normalized modes ----------------
  Phi = zeros(neq, nModes);
  for j = 1:nModes
    Phi(free,j) = V(:,j);
    Phi(:,j)    = Phi(:,j) / sqrt(Phi(:,j)'*M*Phi(:,j));
  end

end
