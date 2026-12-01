clear
clc

%% ---------------- Input ----------------
Corners = [1  0     0     0;                   % tube ends + corners (lines only)
           2  0     0    -1.5;
           3  1.25  0    -1.5;
           4  1.25  0.3   0];


nArc = 16;                                     % elements per bend
nStr = 8;                                      % elements per straight segment


% section groups: 1 = straights, 2 = bends (scalar, or one value per segment / bend)
grpS = 1;
grpA = 2;


R    = 0.5;                                   % bend radius


Mat_Prop.MoE   = 120e9;                        % per material
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;


% S = Section_Properties(grp)


g      = [0 0 -9.81];                          % gravity, for the force vector



%% ---------------- Model ----------------
% [Nodes, IEN, Type, Tag, Vref] = Fillet_Corners(Corners, R, nArc, nStr, grpS, grpA);

[Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);

[ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);


%% ---------------- Element matrices (global axes) ----------------
[Ke_Total, Me_Total] = Element_Matrices(Nodes,IEN,Type,Vref,Mat_Prop);


%% ---------------- Assembly ----------------
K = Assembly_Truss(Ke_Total,Type,ndof,LM,nel,neq);
M = Assembly_Truss(Me_Total,Type,ndof,LM,nel,neq);


%% ---------------- Force Vector ----------------
ge = [g(1) g(2) g(3) 0 0 0 g(1) g(2) g(3) 0 0 0]';                       % rigid translation by g, no rotation
Fe_Total = zeros(12,nel);
for e = 1:nel
    Fe_Total(:,e) = Me_Total(:,:,e)*ge;        % consistent self-weight load
end

F = zeros(neq,1);
for e = 1:nel
    F(LM(:,e)) = F(LM(:,e)) + Fe_Total(:,e);
end


%% ---------------- Boundary conditions: both end nodes clamped ----------------
nS = IEN(1,1);  nE = IEN(2,end);
fixed = [ndof*nS-5:ndof*nS, ndof*nE-5:ndof*nE];
free  = setdiff(1:neq, fixed);

Kf = K(free,free);  Mf = M(free,free);






