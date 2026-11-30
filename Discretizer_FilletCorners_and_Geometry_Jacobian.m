function [Nodes, IEN, Type, Tag, Vref, dX] = Discretizer_FilletCorners_and_Geometry_Jacobian(Corners, R, nArc, nStr, grpS, grpA)
% Corners -> uncondensed beam model (every element a 2-node straight beam)
%            + analytical Jacobian of all node coordinates w.r.t. all corner coordinates.
% Each corner is filleted with radius R; the arc is split into nArc beam elements
% whose nodes lie on the exact circle. Each straight is split into nStr elements.
%
% Corners : [id x y z], tube ends + corners (lines only)
% R       : bend radius
% nArc    : elements per bend (even -> bend apex is a node)
% nStr    : elements per straight segment
% grpS    : section group of straight elements, scalar or one per segment
% grpA    : section group of arc elements,      scalar or one per corner
%
% Nodes   : [id x y z]
% IEN     : 2 x nel
% Type    : 4 x nel  [1 beam; 2 nodes; group; material]
% Tag     : 2 x nel  [1 straight / 2 arc; segment no. / corner no.]
% Vref    : nel x 3  local-z reference (bend-plane normal for arcs, 0 = default)
% dX      : (3*nn) x (3*nc)  dX(3a-2:3a, 3i-2:3i) = d(node a)/d(corner i)
%
% Every 3-vector q carries its differential dq as a 3 x (3*nc) matrix,
% every scalar as a 1 x (3*nc) row.

  P  = Corners(:,2:4);
  nc = size(P,1);
  m  = nc - 2;                             % number of corners
  Nc = 3*nc;                               % number of corner coordinates
  I3 = eye(3);
  if isscalar(grpS), grpS = grpS*ones(1,m+1); end
  if isscalar(grpA), grpA = grpA*ones(1,m);   end

  % ---------- pass 1: which corners bend -> sizes ----------
  bend = false(1,nc);
  for i = 2:m+1
    u = P(i,:)   - P(i-1,:);
    v = P(i+1,:) - P(i,:);
    bend(i) = atan2(norm(cross(u,v)), dot(u,v)) >= 0.5*pi/180;
  end
  nb  = sum(bend);
  nel = (nb+1)*nStr + nb*nArc;
  nn  = nel + 1;

  % ---------- preallocate ----------
  X    = zeros(nn,3);
  dX   = zeros(3*nn,Nc);
  Tag  = zeros(2,nel);
  Grp  = zeros(1,nel);
  Vref = zeros(nel,3);

  X(1,:)    = P(1,:);
  dX(1:3,:) = Corner_Selector(1,Nc);
  a   = 1;                                 % last filled node
  seg = 1;                                 % current straight segment

  % ---------- pass 2: fill ----------
  for i = 2:m+1
    if ~bend(i)
      continue
    end

    li = norm(P(i,:)   - P(i-1,:));
    lo = norm(P(i+1,:) - P(i,:));
    u  = (P(i,:)   - P(i-1,:))/li;
    v  = (P(i+1,:) - P(i,:))/lo;
    theta = atan2(norm(cross(u,v)), dot(u,v));

    du  = (I3 - u'*u)/li * (Corner_Selector(i,Nc)   - Corner_Selector(i-1,Nc));
    dv  = (I3 - v'*v)/lo * (Corner_Selector(i+1,Nc) - Corner_Selector(i,Nc));
    dth = -(v*du + u*dv)/sin(theta);                        % cos(theta) = u.v

    T  = R*tan(theta/2);                                    % tangent length
    dT = R/2*sec(theta/2)^2 * dth;
    A  = P(i,:) - T*u;                                      % arc start
    dA = Corner_Selector(i,Nc) - u'*dT - T*du;

    if dot(A - X(a,:), u) <= 1e-12
      error('Corner %d: bends overlap, not enough straight length.', i-1);
    end

    w  = v - dot(v,u)*u;   w = w/norm(w);                   % in-plane, toward center
    dz = dv - u'*(u*dv + v*du) - dot(u,v)*du;
    dw = (I3 - w'*w) * dz / sin(theta);

    C  = A + R*w;                                           % center
    dC = dA + R*dw;
    b  = cross(u,v)/norm(cross(u,v));                       % bend-plane normal

    % ---- straight: last node -> A ----
    X0 = X(a,:);   dX0 = dX(3*a-2:3*a,:);
    for k = 1:nStr
      s = k/nStr;
      X(a+1,:)            = X0 + (A - X0)*s;
      dX(3*a+1:3*a+3,:)   = (1-s)*dX0 + s*dA;
      Tag(:,a) = [1; seg];   Grp(a) = grpS(seg);
      a = a + 1;
    end

    % ---- arc: X_k = C + R(-cos(phi) w + sin(phi) u), phi = theta k/nArc ----
    for k = 1:nArc
      phi  = theta*k/nArc;
      dphi = (k/nArc)*dth;
      X(a+1,:)            = C + R*(-cos(phi)*w + sin(phi)*u);
      dX(3*a+1:3*a+3,:)   = dC + R*( sin(phi)*w'*dphi - cos(phi)*dw ...
                                   + cos(phi)*u'*dphi + sin(phi)*du );
      Tag(:,a) = [2; i-1];   Grp(a) = grpA(i-1);   Vref(a,:) = b;
      a = a + 1;
    end

    seg = seg + 1;
  end

  % ---------- last straight: last node -> end ----------
  if dot(P(nc,:) - X(a,:), P(nc,:) - P(nc-1,:)) <= 1e-12
    error('Last corner: bend overlaps the tube end.');
  end
  X0 = X(a,:);   dX0 = dX(3*a-2:3*a,:);
  for k = 1:nStr
    s = k/nStr;
    X(a+1,:)          = X0 + (P(nc,:) - X0)*s;
    dX(3*a+1:3*a+3,:) = (1-s)*dX0 + s*Corner_Selector(nc,Nc);
    Tag(:,a) = [1; seg];   Grp(a) = grpS(seg);
    a = a + 1;
  end

  % ---------- output ----------
  Nodes = [(1:nn)' X];
  IEN   = [1:nel; 2:nn];
  Type  = [ones(1,nel); 2*ones(1,nel); Grp; ones(1,nel)];

end


function Ei = Corner_Selector(i, Nc)
% 3 x Nc matrix with I3 in the columns of corner i: dP_i = Ei
  Ei = zeros(3,Nc);
  Ei(1,3*i-2) = 1;
  Ei(2,3*i-1) = 1;
  Ei(3,3*i)   = 1;
end
