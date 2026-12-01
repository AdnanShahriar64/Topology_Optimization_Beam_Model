function Mod = Forward_Pass(x, Opt, Geometry, Mat_Prop)
% Design vector -> FE model -> lowest Opt.k eigenvalues and M-normalized modes.
% Mod.dX = d(node coords)/d(all corner coords), from Fillet_Corners.
%
% Opt fields: Corners0, freeC, D, R, nArc, nStr, grpS, grpA, k

  Corners = Design_To_Corners(x, Opt.Corners0, Opt.freeC, Opt.D);


  [Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);

  [ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);


  %% ---------------- Element matrices (global axes) ----------------
  [Ke_Total, Me_Total] = Element_Matrices(Nodes,IEN,Type,Vref,Mat_Prop);


  %% ---------------- Assembly ----------------
  K = Assembly_Truss(Ke_Total,Type,ndof,LM,nel,neq);
  M = Assembly_Truss(Me_Total,Type,ndof,LM,nel,neq);


  %% ---------------- Boundary conditions: both end nodes clamped ----------------
  nS = IEN(1,1);  nE = IEN(2,end);
  fixed = [ndof*nS-5:ndof*nS, ndof*nE-5:ndof*nE];
  free  = setdiff(1:neq, fixed);

  Kf = K(free,free);  Mf = M(free,free);



  %% ---------------- Eigenvalue problem ----------------
  Phi,Lam] = eig(Kf,Mf);

  [lam,idx] = sort(real(diag(Lam)));

  Phi = Phi(:,idx);

  freq = sqrt(abs(lam))/(2*pi);

  Mod.lam = lam(1:Opt.k);                       % lambda = omega^2
  Mod.f   = freq(1:Opt.k);

  % M-normalize: phi' M phi = 1
  Phi = Modes(:,1:k);
  for j = 1:Opt.k
    Phi(:,j) = Phi(:,j) / sqrt(Phi(:,j)'*M*Phi(:,j));
  end

end


