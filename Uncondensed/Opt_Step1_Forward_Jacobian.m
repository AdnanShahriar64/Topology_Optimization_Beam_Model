clear
clc

%% ---------------- Model data ----------------
Geometry.Group(1).Outer_Radius = 0.009525;     % straights
Geometry.Group(1).Thickness    = 0.0008890;
Geometry.Group(2).Outer_Radius = 0.009525;     % bends
Geometry.Group(2).Thickness    = 0.0008890;

Mat_Prop.MoE   = 120e9;
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;

%% ================= Step 1: design variables and starting point =================
Opt.Corners0 = [1  0     0     0;              % start (fixed)
                2  0     0    -1.5;            % corner 1 (free)
                3  1.25  0    -1.5;            % corner 2 (free)
                4  1.25  0.3   0];             % end (fixed)
Opt.freeC = [2 3];                             % rows of Corners0 that the optimizer moves
Opt.D     = 1.5;                               % scaling length (box size)
Opt.R     = 0.25;
Opt.nArc  = 16;
Opt.nStr  = 8;
Opt.grpS  = 1;
Opt.grpA  = 2;
Opt.k     = 4;                                 % eigenvalues in the bound formulation

% design vector x = free corner coordinates / D
x0 = reshape(Opt.Corners0(Opt.freeC,2:4)', [], 1) / Opt.D;
n  = numel(x0);
fprintf('Step 1: %d free corners -> %d design variables\n', numel(Opt.freeC), n);
disp('  x0 ='); disp(x0');

%% ================= Step 2: forward pass =================
Mod  = Forward_Pass(x0, Opt, Geometry, Mat_Prop);
lam0 = Mod.lam;                                % scaling for the bound formulation
beta = 1;                                      % lambda_j / lam0_j >= beta, starts at 1

fprintf('\nStep 2: forward pass\n');
fprintf('  nodes = %d, elements = %d, DOFs = %d\n', size(Mod.Nodes,1), size(Mod.IEN,2), size(Mod.K,1));
fprintf('  f (Hz)       : %s\n', sprintf('%9.4f', Mod.f));
fprintf('  lambda       : %s\n', sprintf('%9.2f', Mod.lam));
fprintf('  phi''M phi    : %s\n', sprintf('%9.6f', diag(Mod.Phi'*Mod.M*Mod.Phi)));
fprintf('  phi''K phi    : %s  (= lambda)\n', sprintf('%9.2f', diag(Mod.Phi'*Mod.K*Mod.Phi)));

%% ================= Step 3: geometry Jacobian dX/dx =================
% Fillet_Corners already returned d(nodes)/d(all corners) in Mod.dX:
% keep the columns of the free corners, chain rule P = D*x
cols = reshape([3*Opt.freeC-2; 3*Opt.freeC-1; 3*Opt.freeC], 1, []);
J    = Mod.dX(:,cols) * Opt.D;                   % (3*nn) x n,  dX(:) = J dx

fprintf('\nStep 3: geometry Jacobian, size %d x %d, nonzeros %.0f%%\n', ...
        size(J,1), size(J,2), 100*nnz(abs(J)>1e-14)/numel(J));

% ---- check against central finite differences ----
h = 1e-6;
fprintf('  variable   max|J_analytic - J_FD|   max|J|\n');
for p = 1:n
  xp = x0;  xp(p) = xp(p) + h;
  xm = x0;  xm(p) = xm(p) - h;
  Np = Fillet_Corners(Design_To_Corners(xp,Opt.Corners0,Opt.freeC,Opt.D), Opt.R, Opt.nArc, Opt.nStr, 1, 2);
  Nm = Fillet_Corners(Design_To_Corners(xm,Opt.Corners0,Opt.freeC,Opt.D), Opt.R, Opt.nArc, Opt.nStr, 1, 2);
  Jfd = reshape((Np(:,2:4) - Nm(:,2:4))'/(2*h), [], 1);
  fprintf('  x(%d)       %12.3e          %8.4f\n', p, max(abs(J(:,p) - Jfd)), max(abs(J(:,p))));
end

%% ---------------- Picture: how the nodes move for each design variable ----------------
X = Mod.Nodes(:,2:4);
lab = {'x','y','z'};
figure
for p = 1:n
  subplot(2,ceil(n/2),p)
  dXp = reshape(J(:,p),3,[])';                 % node velocity for dx_p = 1
  plot3(Mod.Corners(:,2),Mod.Corners(:,3),Mod.Corners(:,4),'k:'); hold on
  plot3(X(:,1),X(:,2),X(:,3),'k-')
  quiver3(X(:,1),X(:,2),X(:,3),0.2*dXp(:,1),0.2*dXp(:,2),0.2*dXp(:,3),0,'r')
  c = Opt.freeC(ceil(p/3));
  title(sprintf('x(%d): corner %d, %s', p, c-1, lab{mod(p-1,3)+1}))
  daspect([1 1 1]); view(3); grid on
end
