function Corners = Design_To_Corners(x, Corners0, freeC, D)
% Design vector -> corner list.
% x        : design vector, scaled coordinates of the free corners [x;y;z of corner 1; ...]/D
% Corners0 : [id x y z] reference corners (fixed ones are taken from here)
% freeC    : row numbers of the free corners in Corners0
% D        : scaling length (e.g. design box size)

  Corners = Corners0;
  for k = 1:numel(freeC)
    Corners(freeC(k),2:4) = D * x(3*k-2:3*k)';
  end

end
