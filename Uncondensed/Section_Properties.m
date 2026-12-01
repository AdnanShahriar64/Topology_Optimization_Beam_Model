function S = Section_Properties(grp)
% Section properties of group grp.
% Default: circular tube from Outer_Radius and Thickness.
% Any of A, Ix, Iy, Iz, J, ky, kz given in the group overrides the default.
% kflex (optional, default 1) divides Iy and Iz, e.g. a bend flexibility factor.
%
%   Geometry.Group(g).Outer_Radius, .Thickness   (required)
%   Geometry.Group(g).ky, .kz, .A, .Ix, .Iy, .Iz, .J, .kflex   (optional)


  Geometry.Group(1).Outer_Radius = 0.009525;     % straight tube
  Geometry.Group(1).Thickness    = 0.0008890;

  Geometry.Group(2).Outer_Radius = 0.009525;     % bend tube
  Geometry.Group(2).Thickness    = 0.0008890;


  G  = Geometry.Group(grp);
  r  = G.Outer_Radius;
  ri = r - G.Thickness;

  S.A  = pi*(r^2 - ri^2);
  S.Iy = pi*(r^4 - ri^4)/4;
  S.Iz = S.Iy;
  S.Ix = 2*S.Iy;                           % polar, for torsional rotary inertia
  S.J  = S.Ix;                             % torsion constant
  S.ky = 0.53;                             % thin-walled tube shear factor
  S.kz = 0.53;

  names = {'A','Ix','Iy','Iz','J','ky','kz'};
  for k = 1:numel(names)
    if isfield(G, names{k}) && ~isempty(G.(names{k}))
      S.(names{k}) = G.(names{k});
    end
  end

  if isfield(G,'kflex') && ~isempty(G.kflex)
    S.Iy = S.Iy/G.kflex;
    S.Iz = S.Iz/G.kflex;
  end

end
