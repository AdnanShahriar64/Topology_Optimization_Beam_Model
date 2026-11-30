function [Nodes, IEN, Type, Tag, Vref] = Fillet_Corners(Corners, R, nArc, nStr, grpS, grpA)
% Corners -> uncondensed beam model: every element is a 2-node straight beam.
% Each corner is filleted with radius R; the arc is split into nArc beam elements
% whose nodes lie on the exact circle. Each straight is split into nStr elements.
%
% Corners : [id x y z], tube ends + corners (lines only)
% R       : bend radius
% nArc    : elements per bend (even -> bend apex is a node)
% nStr    : elements per straight segment
% grpS    : section group of straight elements, scalar or one per segment (m+1)
% grpA    : section group of arc elements,      scalar or one per bend    (m)
%
% Nodes   : [id x y z]
% IEN     : 2 x nel
% Type    : 4 x nel  [1 beam; 2 nodes; group; material]
% Tag     : 2 x nel  [1 straight / 2 arc; segment no. / bend no.]
% Vref    : nel x 3  local-z reference (bend-plane normal for arcs, 0 = default)

  P = Corners(:,2:4);
  m = size(P,1) - 2;                       % number of corners
  if isscalar(grpS), grpS = grpS*ones(1,m+1); end
  if isscalar(grpA), grpA = grpA*ones(1,m);   end

  X   = P(1,:);                            % start node
  Tag = zeros(2,0);
  Grp = [];
  Vref = zeros(0,3);
  seg = 1;                                 % current straight segment

  for i = 2:m+1

    u = P(i,:)   - P(i-1,:);  u = u/norm(u);
    v = P(i+1,:) - P(i,:);    v = v/norm(v);
    theta = atan2(norm(cross(u,v)), dot(u,v));

    if theta < 0.5*pi/180                  % straight through: no bend
      continue
    end

    T = R*tan(theta/2);
    A = P(i,:) - T*u;

    if dot(A - X(end,:), u) <= 1e-12
      error('Corner %d: bends overlap, not enough straight length.', i-1);
    end

    % straight: last node -> A
    X0 = X(end,:);
    for k = 1:nStr
      X = [X; X0 + (A - X0)*k/nStr];
      Tag  = [Tag [1; seg]];
      Grp  = [Grp grpS(seg)];
      Vref = [Vref; 0 0 0];
    end

    % arc: A -> B on the exact circle
    w  = v - dot(v,u)*u;  w = w/norm(w);   % in-plane, toward the center
    C  = A + R*w;
    b  = cross(u,v)/norm(cross(u,v));      % bend-plane normal
    for k = 1:nArc
      phi = theta*k/nArc;
      X = [X; C + R*(-cos(phi)*w + sin(phi)*u)];
      Tag  = [Tag [2; i-1]];
      Grp  = [Grp grpA(i-1)];
      Vref = [Vref; b];
    end

    seg = seg + 1;
  end

  % last straight: last node -> end
  if dot(P(end,:) - X(end,:), P(end,:) - P(end-1,:)) <= 1e-12
    error('Last corner: bend overlaps the tube end.');
  end
  X0 = X(end,:);
  for k = 1:nStr
    X = [X; X0 + (P(end,:) - X0)*k/nStr];
    Tag  = [Tag [1; seg]];
    Grp  = [Grp grpS(seg)];
    Vref = [Vref; 0 0 0];
  end

  nn  = size(X,1);
  nel = nn - 1;
  Nodes = [(1:nn)' X];
  IEN   = [1:nel; 2:nn];
  Type  = [ones(1,nel); 2*ones(1,nel); Grp; ones(1,nel)];

end
