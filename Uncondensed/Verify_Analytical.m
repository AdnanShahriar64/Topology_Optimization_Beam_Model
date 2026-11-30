clear
clc

Geometry.Group(1).Outer_Radius = 0.009525;
Geometry.Group(1).Thickness    = 0.0008890;
Mat_Prop.MoE   = 120e9;
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;

S  = Section_Properties(Geometry,1);
E  = Mat_Prop.MoE;  nu = Mat_Prop.PoRat;
m  = Mat_Prop.rho*S.A;                          % mass per length
I  = S.Iy;

GeoEB = Geometry;  GeoEB.Group(1).ky = 1e8;  GeoEB.Group(1).kz = 1e8;   % ~no shear

%% ================= Test 1: straight clamped-clamped tube =================
% Euler-Bernoulli: f_n = (beta_n L)^2 / (2 pi L^2) * sqrt(EI/m)
L = 1;
betaL = [4.73004 7.85320 10.99561];
f_exact = betaL.^2/(2*pi*L^2)*sqrt(E*I/m);

fprintf('Test 1: straight clamped-clamped tube, L = %.2f m\n', L);
fprintf('  Euler-Bernoulli exact      : %9.3f %9.3f %9.3f Hz\n', f_exact);
Corners = [1 0 0 0; 2 L 0 0];
for nStr = [2 4 8 16]
  [Nodes,IEN,Type,Tag,Vref] = Fillet_Corners(Corners, 0.25, 16, nStr, 1, 1);
  fE = Modal_Solve(Nodes,IEN,Type,Vref,GeoEB,   Mat_Prop,[1 Nodes(end,1)]);
  fT = Modal_Solve(Nodes,IEN,Type,Vref,Geometry,Mat_Prop,[1 Nodes(end,1)]);
  fE = fE(1:2:6)';  fT = fT(1:2:6)';           % modes come in y/z pairs
  fprintf('  nStr=%2d  no shear (err %%) : %7.3f %7.3f %7.3f  | with shear: %8.3f %8.3f %8.3f Hz\n', ...
          nStr, 100*(fE-f_exact)./f_exact, fT);
end

%% ================= Test 2: free circular ring =================
% In-plane    : f_n = n(n^2-1)/sqrt(n^2+1)    * sqrt(EI/(m Rr^4)) / 2pi
% Out-of-plane: f_n = n(n^2-1)/sqrt(n^2+1+nu) * sqrt(EI/(m Rr^4)) / 2pi   (J = 2I)
Rr = 0.25;
n  = 2:4;
f0 = sqrt(E*I/(m*Rr^4))/(2*pi);
f_in  = n.*(n.^2-1)./sqrt(n.^2+1)    * f0;
f_out = n.*(n.^2-1)./sqrt(n.^2+1+nu) * f0;

fprintf('\nTest 2: free ring, R = %.2f m (n = 2, 3, 4)\n', Rr);
fprintf('  Exact in-plane             : %9.3f %9.3f %9.3f Hz\n', f_in);
fprintf('  Exact out-of-plane         : %9.3f %9.3f %9.3f Hz\n', f_out);
for Nseg = [16 32 64 128]
  ph = 2*pi*(0:Nseg-1)/Nseg;
  Nodes = [(1:Nseg)' Rr*cos(ph') Rr*sin(ph') zeros(Nseg,1)];
  IEN   = [1:Nseg; 2:Nseg 1];
  Type  = [ones(1,Nseg); 2*ones(1,Nseg); ones(1,Nseg); ones(1,Nseg)];
  Vref  = repmat([0 0 1],Nseg,1);
  [f, Modes] = Modal_Solve(Nodes,IEN,Type,Vref,GeoEB,Mat_Prop,[]);
  f = f(7:end);  Modes = Modes(:,7:end);        % drop 6 rigid modes
  inp = sum(Modes(1:6:end,:).^2 + Modes(2:6:end,:).^2) > sum(Modes(3:6:end,:).^2);
  fi = f(inp);  fo = f(~inp);
  fi = fi(1:2:6)';  fo = fo(1:2:6)';            % each ring mode is a pair
  fprintf('  %3d elements, no shear (err %%): in %6.2f %6.2f %6.2f   out %6.2f %6.2f %6.2f\n', ...
          Nseg, 100*(fi-f_in)./f_in, 100*(fo-f_out)./f_out);
end

%% ================= Test 3: route, mesh convergence =================
Corners = [1 0 0 0; 2 0 0 -1.5; 3 1.25 0 -1.5; 4 1.25 0.3 0];
R = 0.25;
fprintf('\nTest 3: route convergence (first 6 frequencies, Hz)\n');
for c = [2 16; 4 16; 8 16; 16 16; 8 4; 8 8; 8 32]'
  [Nodes,IEN,Type,Tag,Vref] = Fillet_Corners(Corners, R, c(2), c(1), 1, 1);
  f = Modal_Solve(Nodes,IEN,Type,Vref,Geometry,Mat_Prop,[1 Nodes(end,1)]);
  fprintf('  nStr=%2d nArc=%2d : %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f\n', c(1), c(2), f(1:6));
end

%% ================= Test 4: separate section for bends =================
fprintf('\nTest 4: bends with their own section group (nStr=8, nArc=16)\n');
Geo2 = Geometry;
Geo2.Group(2) = Geometry.Group(1);              % identical copy -> must match Test 3
[Nodes,IEN,Type,Tag,Vref] = Fillet_Corners(Corners, R, 16, 8, 1, 2);
f = Modal_Solve(Nodes,IEN,Type,Vref,Geo2,Mat_Prop,[1 Nodes(end,1)]);
fprintf('  bend = straight section   : %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f\n', f(1:6));
for kf = [1.5 3]
  Geo2.Group(2).kflex = kf;                     % softer bends
  f = Modal_Solve(Nodes,IEN,Type,Vref,Geo2,Mat_Prop,[1 Nodes(end,1)]);
  fprintf('  bend kflex = %.1f          : %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f\n', kf, f(1:6));
end
