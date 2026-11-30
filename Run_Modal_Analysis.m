clear
clc

%% ---------------- Input ----------------
Corners = [1  0     0     0;                   % tube ends + corners (lines only)
           2  0     0    -1.5;
           3  1.25  0    -1.5;
           4  1.25  0.3   0];
R    = 0.5;                                   % bend radius
nArc = 16;                                     % elements per bend
nStr = 8;                                      % elements per straight segment

% section groups: 1 = straights, 2 = bends (scalar, or one value per segment / bend)
grpS = 1;
grpA = 2;

Geometry.Group(1).Outer_Radius = 0.009525;     % straight tube
Geometry.Group(1).Thickness    = 0.0008890;

Geometry.Group(2).Outer_Radius = 0.009525;     % bend tube
Geometry.Group(2).Thickness    = 0.0008890;
% Geometry.Group(2).kflex = 1.5;               % optional: bend flexibility (Iy, Iz / kflex)
% Geometry.Group(2).Iy = ...;                  % optional: override any of A, Ix, Iy, Iz, J, ky, kz

Mat_Prop.MoE   = 120e9;                        % per material
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;

g      = [0 0 -9.81];                          % gravity, for the force vector
nModes = 6;

%% ---------------- Model ----------------
% [Nodes, IEN, Type, Tag, Vref] = Fillet_Corners(Corners, R, nArc, nStr, grpS, grpA);

[Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);

[ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);

%% ---------------- Element matrices (global axes) ----------------
[Ke_Total, Me_Total] = Element_Matrices(Nodes,IEN,Type,Vref,Geometry,Mat_Prop);

ge = [g 0 0 0 g 0 0 0]';                       % rigid translation by g, no rotation
Fe_Total = zeros(12,nel);
for e = 1:nel
    Fe_Total(:,e) = Me_Total(:,:,e)*ge;        % consistent self-weight load
end

%% ---------------- Assembly ----------------
K = Assembly_Truss(Ke_Total,Type,ndof,LM,nel,neq);
M = Assembly_Truss(Me_Total,Type,ndof,LM,nel,neq);

F = zeros(neq,1);
for e = 1:nel
    F(LM(:,e)) = F(LM(:,e)) + Fe_Total(:,e);
end

%% ---------------- Boundary conditions: both end nodes clamped ----------------
nS = IEN(1,1);  nE = IEN(2,end);
fixed = [ndof*nS-5:ndof*nS, ndof*nE-5:ndof*nE];
free  = setdiff(1:neq, fixed);

Kf = K(free,free);  Mf = M(free,free);

fprintf('Nodes = %d, elements = %d (%d straight, %d in bends), DOFs = %d\n', ...
        nnp, nel, sum(Tag(1,:)==1), sum(Tag(1,:)==2), neq);
fprintf('Total mass = %.4f kg (from M), %.4f kg (from F/g)\n', ...
        sum(sum(M(1:6:end,1:6:end))), -sum(F(3:6:end))/9.81);

%% ---------------- Static check (self weight) ----------------
U = zeros(neq,1);
U(free) = Kf\F(free);
fprintf('Max displacement under self weight = %.3e m\n', max(abs([U(1:6:end); U(2:6:end); U(3:6:end)])));

%% ---------------- Eigenvalue problem ----------------
[Phi,Lam] = eig(Kf,Mf);
[lam,idx] = sort(real(diag(Lam)));
Phi = Phi(:,idx);

freq = sqrt(abs(lam))/(2*pi);
fprintf('\n Mode   Frequency (Hz)\n');
for i = 1:nModes
    fprintf('%4d   %12.3f\n', i, freq(i));
end

Modes = zeros(neq,nModes);
Modes(free,:) = Phi(:,1:nModes);

%% ---------------- Plot mode shapes ----------------
X = Nodes(:,2:4);
Lmax = max(max(X) - min(X));

figure
for i = 1:min(nModes,6)
    subplot(2,3,i)
    u = reshape(Modes(:,i),6,nnp)';
    u = u(:,1:3);
    s = 0.15*Lmax/max(abs(u(:)));
    plot3(Corners(:,2),Corners(:,3),Corners(:,4),'k:'); hold on
    plot3(X(:,1),X(:,2),X(:,3),'k-')
    plot3(X(:,1)+s*u(:,1),X(:,2)+s*u(:,2),X(:,3)+s*u(:,3),'r-','LineWidth',1.5)
    title(sprintf('Mode %d: %.2f Hz',i,freq(i)))
    daspect([1 1 1]); view(3); grid on
end
