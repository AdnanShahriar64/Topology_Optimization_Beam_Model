function [Ke_Total, Me_Total] = Element_Matrices(Nodes, IEN, Type, Vref, Geometry, Mat_Prop)
% 12x12 stiffness and mass of every element, in global axes.
% Section from Type(3,e) (group), material from Type(4,e).

  nel = size(IEN,2);
  Ke_Total = zeros(12,12,nel);
  Me_Total = zeros(12,12,nel);

  for e = 1:nel
    S   = Section_Properties(Geometry, Type(3,e));
    mat = Type(4,e);
    E   = Mat_Prop.MoE(mat);
    rho = Mat_Prop.rho(mat);
    G   = E/(2*(1+Mat_Prop.PoRat(mat)));

    vref = Vref(e,:);
    if norm(vref) == 0, vref = []; end
    [T,a] = Transformation_Matrix_Gen(Nodes(IEN(1,e),2:4), Nodes(IEN(2,e),2:4), vref);

    [KeT,MeT] = Truss_3D_Elemental_Stiffness_Matrix(E,rho,S.A,a);
    [KeB,MeB] = Beam_3D_Elemental_Stiffness_Matrix(G,E,rho,S.A,a,S.J,S.Ix,S.Iy,S.Iz,S.ky,S.kz);

    Ke_Total(:,:,e) = T'*(KeT+KeB)*T;
    Me_Total(:,:,e) = T'*(MeT+MeB)*T;
  end

end
