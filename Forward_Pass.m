function Mod = Forward_Pass(x, Opt, Geometry, Mat_Prop)
% Design vector -> FE model -> lowest Opt.k eigenvalues and M-normalized modes.
% Mod.dX = d(node coords)/d(all corner coords), from Fillet_Corners.
%
% Opt fields: Corners0, freeC, D, R, nArc, nStr, grpS, grpA, k

  Mod.Corners = Design_To_Corners(x, Opt.Corners0, Opt.freeC, Opt.D);

  [Mod.Nodes, Mod.IEN, Mod.Type, Mod.Tag, Mod.Vref, Mod.dX] = ...
      Fillet_Corners(Mod.Corners, Opt.R, Opt.nArc, Opt.nStr, Opt.grpS, Opt.grpA);

  nE = Mod.Nodes(end,1);                                   % tube end node
  [freq, Modes, Mod.K, Mod.M] = Modal_Solve(Mod.Nodes, Mod.IEN, Mod.Type, Mod.Vref, ...
                                            Geometry, Mat_Prop, [1 nE]);

  Mod.lam = (2*pi*freq(1:Opt.k)).^2;                       % lambda = omega^2
  Mod.f   = freq(1:Opt.k);

  % M-normalize: phi' M phi = 1
  Mod.Phi = Modes(:,1:Opt.k);
  for j = 1:Opt.k
    Mod.Phi(:,j) = Mod.Phi(:,j) / sqrt(Mod.Phi(:,j)'*Mod.M*Mod.Phi(:,j));
  end

end
