clear
clc

%% ---------------- Input: model ----------------
R    = 0.25;                                    % bend radius
nArc = 16;                                     % elements per bend
nStr = 8;                                      % elements per straight segment

% section groups: 1 = straights, 2 = bends (scalar, or one value per segment / bend)
% tube sizes of each group are set in Section_Properties.m
grpS = 1;
grpA = 2;

Mat_Prop.MoE   = 120e9;                        % per material
Mat_Prop.PoRat = 0.34;
Mat_Prop.rho   = 8940;

g      = [0 0 -9.81];                          % gravity, for the force vector
nModes = 6;

%% ---------------- Input: route ----------------
InputType = 'route';                           % 'route', 'corners', 'points' or 'generate'

switch InputType

  case 'route'                                 % follow the tube piece by piece (All.txt)
    Pts = [ 1   70.92  328.82   70.92;         % [id x y z], mm
            2   88.88  328.82   88.88;
            3   88.99  303.28   88.99;         % elbow #2 center
            4  106.84  303.42  106.84;
            5  106.84  176.42  106.84;
            6  113.37  174.24  131.19;         % U-bend #4 center
            7  119.90  172.06  155.55;
            8  132.48  432.90  199.29;
            9  138.62  430.90  223.77;         % U-bend #6 center
           10  144.76  428.91  248.26;
           11  144.76  362.22  248.26;
           12  144.76  362.22  273.66;         % U-bend #8 center
           13  144.76  362.22  299.06;
           14  144.76  428.09  299.06];
    Pts(:,2:4) = Pts(:,2:4)*1e-3;              % mm -> m

    Seg = [1   1  2  0  1;                     % [type n1 n2 nc grp], type 1 straight / 2 bend
           2   2  4  3  2;                     % elbow #2
           1   4  5  0  1;
           2   5  7  6  2;                     % U-bend #4
           1   7  8  0  1;
           2   8 10  9  2;                     % U-bend #6
           1  10 11  0  1;
           2  11 13 12  2;                     % U-bend #8
           1  13 14  0  1];
    Corners = [];

  case 'corners'                               % tube ends + corners (lines only)
    Corners = [1  0     0     0;
               2  0     0    -1.5;
               3  1.25  0    -1.5;
               4  1.25  0.3   0];

  case 'points'                                % centerline points from a CAD file
    CAD_File = 'tube_points.csv';              % numeric file, one point per row: x y z
    Points   = load(CAD_File);
    Corners  = Points_To_Corners(Points);      % placeholder, not implemented yet

  case 'generate'                              % starting route from ports + design box
    nB      = 5;                               % number of bends
    P_in    = [0 0 0];                         % compressor inlet position
    ang_in  = [0 90];                          % [azimuth elevation] deg, leaving the compressor
    P_out   = [1 0.5 1];                       % outdoor coil position
    ang_out = [0 0];                           % [azimuth elevation] deg, entering the coil
    Box     = [-0.2 1.2; -0.2 0.7; 0 1.2];     % [xmin xmax; ymin ymax; zmin zmax]
    Lstub   = 0.15;                            % straight length at each port
    for trial = 1:100                          % redraw until the bends fit with radius R
      Corners = Route_Generator(nB, P_in, ang_in, P_out, ang_out, Box, Lstub);
      try
        Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);
        break
      catch
      end
    end
    fprintf('Random route accepted after %d draw(s)\n', trial);

  otherwise
    error('InputType must be ''route'', ''corners'', ''points'' or ''generate''.');
end

%% ---------------- Model ----------------
if strcmp(InputType,'route')
    [Nodes, IEN, Type, Tag, Vref] = Route_Builder(Pts, Seg, nArc, nStr);
else
    [Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA);
end

[ndof,nel,neq,nnp,LM] = Geometry_Model_Parameters_Preprocessor(Nodes,IEN,Type);

%% ---------------- Element matrices (global axes) ----------------
[Ke_Total, Me_Total] = Element_Matrices(Nodes,IEN,Type,Vref,Mat_Prop);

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
Ftot = [sum(F(1:6:end)) sum(F(2:6:end)) sum(F(3:6:end))];   % total self-weight = mass * g
fprintf('Total mass = %.4f kg (from M), %.4f kg (from F)\n', ...
        sum(sum(M(1:6:end,1:6:end))), dot(Ftot,g)/dot(g,g));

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
    if ~isempty(Corners)
        plot3(Corners(:,2),Corners(:,3),Corners(:,4),'k:');
    end
    hold on
    if strcmp(InputType,'points')
        plot3(Points(:,1),Points(:,2),Points(:,3),'b.')
    end
    plot3(X(:,1),X(:,2),X(:,3),'k-')
    plot3(X(:,1)+s*u(:,1),X(:,2)+s*u(:,2),X(:,3)+s*u(:,3),'r-','LineWidth',1.5)
    title(sprintf('Mode %d: %.2f Hz',i,freq(i)))
    daspect([1 1 1]); view(3); grid on
end
