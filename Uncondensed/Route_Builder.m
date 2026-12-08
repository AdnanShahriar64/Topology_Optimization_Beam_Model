function [Nodes, IEN, Type, Tag, Vref] = Route_Builder(Pts, Seg, nArc, nStr)
% Build the beam model by following the tube piece by piece (no corners, no fillet).
%
% Pts  : [id x y z]            listed points (tangent points, bend centers)
% Seg  : [type n1 n2 nc grp]   one row per tube piece, start -> end
%        type 1 = straight, 2 = bend; n1, n2 = start/end point id; nc = bend center id (0 for straight)
% nArc : elements per bend
% nStr : elements per straight
%
% Nodes : [id x y z]
% IEN   : 2 x nel
% Type  : 4 x nel  [1 beam; 2 nodes; group; material]
% Tag   : 2 x nel  [1 straight / 2 bend; row of Seg]
% Vref  : nel x 3  local-z reference (bend-plane normal for bends, 0 = default)

  nS  = size(Seg,1);
  nel = nStr*sum(Seg(:,1)==1) + nArc*sum(Seg(:,1)==2);
  nn  = nel + 1;

  X    = zeros(nn,3);
  Tag  = zeros(2,nel);
  Grp  = zeros(1,nel);
  Vref = zeros(nel,3);

  tex = [];                                        % exit tangent of the previous bend

  X(1,:) = Point(Pts, Seg(1,2));
  a = 1;                                           % last filled node

  for s = 1:nS

    P1 = Point(Pts, Seg(s,2));
    P2 = Point(Pts, Seg(s,3));
    if norm(P1 - X(a,:)) > 1e-6*norm(P2 - P1)
      warning('Piece %d does not start where piece %d ended (gap %.3g).', s, s-1, norm(P1 - X(a,:)));
    end

    if Seg(s,1) == 1                               % ---------- straight ----------
      if ~isempty(tex)                             % kink after a bend
        Report_Kink(tex, P2 - P1, s);
      end
      for k = 1:nStr
        X(a+1,:) = P1 + (P2 - P1)*k/nStr;
        Tag(:,a) = [1; s];   Grp(a) = Seg(s,5);
        a = a + 1;
      end
      tex = [];

    else                                           % ---------- bend ----------
      C  = Point(Pts, Seg(s,4));
      rA = norm(P1 - C);
      rB = norm(P2 - C);
      e1 = (P1 - C)/rA;                            % center -> start

      % in-plane direction at the start = direction the tube is travelling
      if a > 1
        t = X(a,:) - X(a-1,:);
      else
        t = P2 - C;                                % bend is the first piece
      end
      e2 = t - dot(t,e1)*e1;   e2 = e2/norm(e2);
      if a > 1                                     % kink before the bend
        Report_Kink(t, e2, s);
      end

      % sweep angle from start to end, measured toward e2
      d   = P2 - C;
      phB = atan2(dot(d,e2), dot(d,e1));
      if phB <= 0, phB = phB + 2*pi; end

      % part of the end point outside the plane (inconsistent data): blended in
      off = d - dot(d,e1)*e1 - dot(d,e2)*e2;

      for k = 1:nArc
        f   = k/nArc;
        phi = f*phB;
        r   = rA + (rB - rA)*f;                    % radius blended if rA ~= rB
        X(a+1,:) = C + r*(cos(phi)*e1 + sin(phi)*e2) + f*off;
        Tag(:,a) = [2; s];   Grp(a) = Seg(s,5);   Vref(a,:) = cross(e1,e2);
        a = a + 1;
      end

      tex = -sin(phB)*e1 + cos(phB)*e2;            % tangent at the end of the bend

      fprintf('Bend %d: R = %.4g / %.4g, sweep = %.1f deg, out-of-plane = %.2g\n', ...
              s, rA, rB, phB*180/pi, norm(off));
    end
  end

  Nodes = [(1:nn)' X];
  IEN   = [1:nel; 2:nn];
  Type  = [ones(1,nel); 2*ones(1,nel); Grp; ones(1,nel)];

end


function P = Point(Pts, id)
% coordinates of point id
  P = Pts(Pts(:,1) == id, 2:4);
end


function Report_Kink(t1, t2, s)
% print the angle between the tube direction before and after the start of piece s
  kink = atan2(norm(cross(t1,t2)), dot(t1,t2))*180/pi;
  if kink > 0.1
    fprintf('  kink of %.1f deg at the start of piece %d\n', kink, s);
  end
end
