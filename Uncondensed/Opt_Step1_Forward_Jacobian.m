clear
clc

%% ---------------- Input ----------------
Corners0 = [1  0     0     0;                  % start (fixed)
            2  0     0    -1.5;                % corner 1 (free)
            3  1.25  0    -1.5;                % corner 2 (free)
            4  1.25  0.3   0
            ];                 % end (fixed)
freeC = [2 3];                                 % rows of Corners0 the optimizer moves

R      = 0.25;                                 % bend radius
nArc   = 16;                                   % elements per bend
nStr   = 8;                                    % elements per straight segment
grpS   = 1;                                    % section group of straights
grpA   = 2;                                    % section group of bends
nModes = 4;                                    % eigenvalues used by the optimizer

Mat_Prop.MoE   = 120e9;
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;

%% ================= Step 1: design variables =================
% x = coordinates of the free corners, in metres: [x1 y1 z1 x2 y2 z2 ...]'

nFree = length(freeC);
x0 = zeros(3*nFree,1);
for i = 1:nFree
    c = freeC(i);

    x0(3*i-2) = Corners0(c,2);
    x0(3*i-1) = Corners0(c,3);
    x0(3*i)   = Corners0(c,4);
end



n  = numel(x0);

% x -> corners: free rows from x, fixed rows unchanged
Corners = Corners0;
for i = 1:nFree
    c = freeC(i);

    Corners(c,2) = x0(3*i-2);
    Corners(c,3) = x0(3*i-1);
    Corners(c,4) = x0(3*i);
end



fprintf('Step 1: %d free corners -> %d design variables\n', numel(freeC), n);
fprintf('  x0 = %s\n', sprintf('%8.4f', x0));

%% ================= Step 2: forward pass =================
[lam, Phi, K, M, Nodes, IEN, Type, Vref, LM, dX] =  Forward_Pass(Corners, R, nArc, nStr, grpS, grpA, Mat_Prop, nModes);




lam0 = lam;                                    % reference values for the bound formulation
beta = 1;

fprintf('\nStep 2: forward pass\n');
fprintf('  nodes = %d, elements = %d, DOFs = %d\n', size(Nodes,1), size(IEN,2), size(K,1));
fprintf('  f (Hz)    : %s\n', sprintf('%10.4f', sqrt(lam)/(2*pi)));
fprintf('  lambda    : %s\n', sprintf('%10.2f', lam));
fprintf('  phi''M phi : %s\n', sprintf('%10.6f', diag(Phi'*M*Phi)));
fprintf('  phi''K phi : %s  (= lambda)\n', sprintf('%10.2f', diag(Phi'*K*Phi)));

%% ================= Step 3: geometry Jacobian dX/dx =================
% dX is w.r.t. all corners; keep the columns of the free corners

cols = zeros(1,3*nFree);

for i = 1:nFree
    c = freeC(i);

    cols(3*i-2) = 3*c-2;
    cols(3*i-1) = 3*c-1;
    cols(3*i)   = 3*c;
end


J    = dX(:,cols);                             % (3*nn) x n,  dX(:) = J dx



fprintf('\nStep 3: geometry Jacobian, size %d x %d\n', size(J,1), size(J,2));

% check against central finite differences
h = 1e-6;
fprintf('  variable   max|J - J_FD|   max|J|\n');
for p = 1:n
  xp = x0;  xp(p) = xp(p) + h;
  xm = x0;  xm(p) = xm(p) - h;
  Cp = Corners0;  Cp(freeC,2:4) = reshape(xp,3,[])';
  Cm = Corners0;  Cm(freeC,2:4) = reshape(xm,3,[])';
  Np = Discretizer_FilletCorners_and_Geometry_Jacobian(Cp, R, nArc, nStr, grpS, grpA);
  Nm = Discretizer_FilletCorners_and_Geometry_Jacobian(Cm, R, nArc, nStr, grpS, grpA);
  Jfd = reshape((Np(:,2:4) - Nm(:,2:4))'/(2*h), [], 1);
  fprintf('  x(%d)      %10.2e    %8.4f\n', p, max(abs(J(:,p) - Jfd)), max(abs(J(:,p))));
end

%% ---------------- Picture: how the nodes move for each design variable ----------------
X = Nodes(:,2:4);
lab = {'x','y','z'};
figure
for p = 1:n
  subplot(2,ceil(n/2),p)
  dXp = reshape(J(:,p),3,[])';                 % node motion for dx_p = 1 m
  plot3(Corners(:,2),Corners(:,3),Corners(:,4),'k:'); hold on
  plot3(X(:,1),X(:,2),X(:,3),'k-')
  quiver3(X(:,1),X(:,2),X(:,3),0.3*dXp(:,1),0.3*dXp(:,2),0.3*dXp(:,3),0,'r')
  title(sprintf('x(%d): corner %d, %s', p, freeC(ceil(p/3))-1, lab{mod(p-1,3)+1}))
  daspect([1 1 1]); view(3); grid on
end
