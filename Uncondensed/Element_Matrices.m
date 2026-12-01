function [Ke_Total, Me_Total] = Element_Matrices(Nodes, IEN, Type, Vref, Mat_Prop)
% 12x12 stiffness and mass of every element, in global axes.
% Section from Type(3,e) (group), material from Type(4,e).

  nel = size(IEN,2);
  Ke_Total = zeros(12,12,nel);
  Me_Total = zeros(12,12,nel);

  for e = 1:nel
    S   = Section_Properties(Type(3,e));

    mat = Type(4,e);
    E   = Mat_Prop.MoE(mat);
    rho = Mat_Prop.rho(mat);
    G   = E/(2*(1+Mat_Prop.PoRat(mat)));

    vref = Vref(e,:);
    if norm(vref) == 0
      vref = [];
    end

    [T,a] = Transformation_Matrix_Gen(Nodes(IEN(1,e),2:4), Nodes(IEN(2,e),2:4), vref);

    [KeT,MeT] = Truss_3D_Elemental_Stiffness_Matrix(E,rho,S.A,a);
    [KeB,MeB] = Beam_3D_Elemental_Stiffness_Matrix(G,E,rho,S.A,a,S.J,S.Ix,S.Iy,S.Iz,S.ky,S.kz);

    Ke_Total(:,:,e) = T'*(KeT+KeB)*T;
    Me_Total(:,:,e) = T'*(MeT+MeB)*T;

  end

end



function[KeT,MeT]=Truss_3D_Elemental_Stiffness_Matrix(E,rho,A,a)


%% Obtain Stiffness matrix of Truss section for E=1, rho=1

% if e==1
%     fprintf('       Called Function (several times): Truss_3D_Elemental_Stiffness_Matrix\n')
%     fprintf('              Location:%s\n',pwd)
%     fprintf('              Purpose: Obtain Stiffness and Mass matrix for Truss section for each element\n')
% end
    V=A*a;

%% Truss part
    KeT=zeros(12,12);
    KeT(1,1)=A*E/(2*a);
    KeT(1,6+1)=-A*E/(2*a);
    KeT(6+1,1)=-A*E/(2*a);
    KeT(6+1,6+1)=A*E/(2*a);

    MeT=zeros(12,12);
    MeT(1,1)=70;
    MeT(1,6+1)=35;
    MeT(6+1,1)=35;
    MeT(6+1,6+1)=70;
    MeT=MeT*(rho*V)/105;


end



function[KeB,MeB]=Beam_3D_Elemental_Stiffness_Matrix(G,E,rho,A,a,J,Ix,Iy,Iz,ky,kz)


%% Obtain Stiffness matrix of Beam section for E=1, rho=1

% if e==1
%     fprintf('       Called Function (several times): Beam_3D_Elemental_Stiffness_Matrix\n')
%     fprintf('              Location:%s\n',pwd)
%     fprintf('              Purpose: Obtain Stiffness and Mass matrix for Bending component of each element\n\n')
% end

% | Input | Description | SI units |
% |---|---|---|
% | `G`   | Shear modulus, used for torsional stiffness and transverse shear stiffness. | Pa |
% | `Ey`  | Young’s modulus used for bending **about local \(y\)**, associated with displacement along local \(z\). | Pa |
% | `Ez`  | Young’s modulus used for bending **about local \(z\)**, associated with displacement along local \(y\). | Pa |
% | `rho` | Material mass density. | kg/m³ |
% | `A`   | Cross-sectional area. | m² |
% | `a`   | **Half the element length:** \(a=L/2\). | m |
% | `J`   | Saint-Venant torsion constant, used in torsional rigidity \(GJ\). Equals the polar area moment for circular sections. | m⁴ |
% | `Ix`  | Polar second moment of area about the longitudinal local \(x\)-axis, used for torsional rotary inertia: \(I_x=I_y+I_z\). | m⁴ |
% | `Iy`  | Second moment of area about local \(y\), used for bending rigidity \(E_yI_y\) and rotary inertia about \(y\). | m⁴ |
% | `Iz`  | Second moment of area about local \(z\), used for bending rigidity \(E_zI_z\) and rotary inertia about \(z\). | m⁴ |
% | `ky`  | Shear correction factor for transverse displacement along local \(y\); effective shear rigidity is \(k_yGA\). | Dimensionless |
% | `kz`  | Shear correction factor for transverse displacement along local \(z\); effective shear rigidity is \(k_zGA\). | Dimensionless |

Ey = E; Ez = E;
ax = a; ay = a; az = a;

V=A*a;
rx2=(Ix/A);

Phiz=3*Ez*Iz/(ky*G*A*az^2);
Phiy=3*Ey*Iy/(kz*G*A*ay^2);



%% Beam Stiffness part
    % TrK=zeros(12,12);
    %    u1     v1                              w1                              Ax1          Ay1                             Az1

   KeB1=[0      0                               0                               0            0                               0                               0    0                               0                               0           0                               0
         0      3*Ez*Iz/(2*az^3*(1+Phiz))       0                               0            0                               3*Ez*Iz/(2*az^2*(1+Phiz))       0   -3*Ez*Iz/(2*az^3*(1+Phiz))       0                               0           0                               3*Ez*Iz/(2*az^2*(1+Phiz))
         0      0                               3*Ey*Iy/(2*ay^3*(1+Phiy))       0           -3*Ey*Iy/(2*ay^2*(1+Phiy))       0                               0    0                              -3*Ey*Iy/(2*ay^3*(1+Phiy))       0          -3*Ey*Iy/(2*ay^2*(1+Phiy))       0
         0      0                               0                               G*J/(2*ax)   0                               0                               0    0                               0                              -G*J/(2*ax)  0                               0
         0      0                               0                               0            (4+Phiy)*Ey*Iy/(2*ay*(1+Phiy))  0                               0    0                               3*Ey*Iy/(2*ay^2*(1+Phiy))       0           (2-Phiy)*Ey*Iy/(2*ay*(1+Phiy))  0
         0      0                               0                               0            0                               (4+Phiz)*Ez*Iz/(2*az*(1+Phiz))  0   -3*Ez*Iz/(2*az^2*(1+Phiz))       0                               0           0                               (2-Phiz)*Ez*Iz/(2*az*(1+Phiz))
         0      0                               0                               0            0                               0                               0    0                               0                               0           0                               0
         0      0                               0                               0            0                               0                               0    3*Ez*Iz/(2*az^3*(1+Phiz))       0                               0           0                              -3*Ez*Iz/(2*az^2*(1+Phiz))
         0      0                               0                               0            0                               0                               0    0                               3*Ey*Iy/(2*ay^3*(1+Phiy))       0           3*Ey*Iy/(2*ay^2*(1+Phiy))       0
         0      0                               0                               0            0                               0                               0    0                               0                               G*J/(2*ax)  0                               0
         0      0                               0                               0            0                               0                               0    0                               0                               0           (4+Phiy)*Ey*Iy/(2*ay*(1+Phiy))  0
         0      0                               0                               0            0                               0                               0    0                               0                               0           0                               (4+Phiz)*Ez*Iz/(2*az*(1+Phiz))];


     KeB=KeB1+KeB1';
     for i=1:12
         KeB(i,i)=KeB1(i,i);
     end


%% Mass matrix
   Mz1=(78+147*Phiz+70*Phiz^2+63*Iz/(A*a^2))/(1+Phiz)^2;
   Mz2=((22+38.5*Phiz+17.5*Phiz^2)*a+(10.5-52.5*Phiz)*Iz/(A*a))/(1+Phiz)^2;
   Mz3=(27+63*Phiz+35*Phiz^2-63*Iz/(A*a^2))/(1+Phiz)^2;
   Mz4=(-(13+31.5*Phiz+17.5*Phiz^2)*a+(10.5-52.5*Phiz)*Iz/(A*a))/(1+Phiz)^2;
   Mz5=((8+14*Phiz+7*Phiz^2)*a^2+(28+35*Phiz+70*Phiz^2)*Iz/A)/(1+Phiz)^2;
   Mz6=(-(6+14*Phiz+7*Phiz^2)*a^2+(-7-35*Phiz+35*Phiz^2)*Iz/A)/(1+Phiz)^2;

   My1=(78+147*Phiy+70*Phiy^2+63*Iy/(A*a^2))/(1+Phiy)^2;
   My2=((22+38.5*Phiy+17.5*Phiy^2)*a+(10.5-52.5*Phiy)*Iy/(A*a))/(1+Phiy)^2;
   My3=(27+63*Phiy+35*Phiy^2-63*Iy/(A*a^2))/(1+Phiy)^2;
   My4=(-(13+31.5*Phiy+17.5*Phiy^2)*a+(10.5-52.5*Phiy)*Iy/(A*a))/(1+Phiy)^2;
   My5=((8+14*Phiy+7*Phiy^2)*a^2+(28+35*Phiy+70*Phiy^2)*Iy/A)/(1+Phiy)^2;
   My6=(-(6+14*Phiy+7*Phiy^2)*a^2+(-7-35*Phiy+35*Phiy^2)*Iy/A)/(1+Phiy)^2;

   MeB1=rho*V/105*[  0    0     0       0        0       0      0       0       0       0          0        0
                     0    Mz1   0       0        0       Mz2    0       Mz3     0       0          0        Mz4
                     0    0     My1     0       -My2     0      0       0       My3     0         -My4      0
                     0    0     0       70*rx2   0       0      0       0       0       35*rx2     0        0
                     0    0     0       0        My5     0      0       0       My4     0          My6      0
                     0    0     0       0        0       Mz5    0      -Mz4     0       0          0        Mz6
                     0    0     0       0        0       0      0       0       0       0          0        0
                     0    0     0       0        0       0      0       Mz1     0       0          0       -Mz2
                     0    0     0       0        0       0      0       0       My1     0          My2      0
                     0    0     0       0        0       0      0       0       0       70*rx2     0        0
                     0    0     0       0        0       0      0       0       0       0          My5      0
                     0    0     0       0        0       0      0       0       0       0          0        Mz5];


     MeB=MeB1+MeB1';
     for i=1:12
         MeB(i,i)=MeB1(i,i);
     end


end



function [T,a] = Transformation_Matrix_Gen(X1,X2,vref)

if nargin < 3 || isempty(vref)
  vref = [0 0 1];
end


d = X2(:)' - X1(:)';
L = norm(d);

if L == 0
  error('Transformation_Matrix_Gen: the two nodes coincide.');
end

a = L/2;

ex = d/L;                                  % local x: along the beam

% local z: reference direction with its axial part removed
ez = vref(:)' - dot(vref(:)',ex)*ex;
if norm(ez) < 1e-8*norm(vref)              % beam parallel to vref: fall back
    vref = [0 1 0];
    ez = vref - dot(vref,ex)*ex;
end
ez = ez/norm(ez);

ey = cross(ez,ex);                         % local y completes right-hand set

R = [ex; ey; ez];                          % rows = local axes in global coords
T = blkdiag(R,R,R,R);                      % u, theta at node 1 and node 2

end
