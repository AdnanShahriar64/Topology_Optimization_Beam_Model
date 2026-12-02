function Corners = Points_To_Corners(Points)
% PLACEHOLDER: CAD centerline points -> corner list for Discretizer_FilletCorners_and_Geometry_Jacobian.
%
% Points  : [n x 3] centerline coordinates from a CAD file, ordered start -> end
% Corners : [id x y z], tube ends + corners (intersections of the straight lines)
%
% To be implemented: detect straight runs, fit a line to each,
% intersect neighbouring lines -> corners, first/last point -> tube ends.

  error('Points_To_Corners: not implemented yet. Use InputType = ''corners'' for now.');

end


InputType = 'corners';                         % 'corners' or 'points'

switch InputType

  case 'corners'                               % tube ends + corners (lines only)
    Corners = [1  0     0     0;
               2  0     0    -1.5;
               3  1.25  0    -1.5;
               4  1.25  0.3   0];

  case 'points'                                % centerline points from a CAD file
    CAD_File = 'tube_points.csv';              % numeric file, one point per row: x y z
    Points   = load(CAD_File);
    Corners  = Points_To_Corners(Points);      % placeholder, not implemented yet

  otherwise
    error('InputType must be ''corners'' or ''points''.');
end
