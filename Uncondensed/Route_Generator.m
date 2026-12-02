function Corners = Route_Generator(nB, P_in, ang_in, P_out, ang_out, Box, Lstub)
% Random starting corners between compressor inlet and outdoor coil.
%
% nB      : number of bends (>= 2: one at the end of each port stub + nB-2 random)
% P_in    : [x y z] compressor inlet position
% ang_in  : [azimuth elevation] (deg) direction the tube leaves the compressor
% P_out   : [x y z] outdoor coil position
% ang_out : [azimuth elevation] (deg) direction the tube enters the coil
% Box     : [xmin xmax; ymin ymax; zmin zmax] design space for the random corners
% Lstub   : straight length along each port direction
%
% Corners : [id x y z]

  % port directions from [azimuth elevation]
  d_in  = [cosd(ang_in(2))*cosd(ang_in(1)),   cosd(ang_in(2))*sind(ang_in(1)),   sind(ang_in(2))];
  d_out = [cosd(ang_out(2))*cosd(ang_out(1)), cosd(ang_out(2))*sind(ang_out(1)), sind(ang_out(2))];

  S1 = P_in  + Lstub*d_in;                     % first bend
  S2 = P_out - Lstub*d_out;                    % last bend

  % random corners in the box
  Mid = zeros(nB-2,3);
  for k = 1:nB-2
    Mid(k,:) = Box(:,1)' + rand(1,3).*(Box(:,2) - Box(:,1))';
  end

  % order them from inlet to coil
  [~,order] = sort((Mid - S1)*(S2 - S1)');
  Mid = Mid(order,:);

  X = [P_in; S1; Mid; S2; P_out];
  Corners = [(1:size(X,1))' X];

end
