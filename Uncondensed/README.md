# Tube route beam model — uncondensed

Every element is a 2-node 3D Timoshenko beam (12 DOF). Bends are filleted from corner
points and discretized into beam elements whose nodes lie on the exact circle. No static
condensation, so arc interiors are real global nodes.

## Files

| File | Purpose |
|---|---|
| `Run_Modal_Analysis.m` | Main script: corners → model → K, M, F → clamp ends → static check → modes → plot |
| `Verify_Analytical.m` | Checks against Euler–Bernoulli beam, free ring formulas, mesh convergence, bend groups |
| `Fillet_Corners.m` | Corners + R → `Nodes`, `IEN`, `Type`, `Tag`, `Vref` |
| `Section_Properties.m` | Section of a group: circular tube by default, any property can be overridden |
| `Element_Matrices.m` | 12×12 stiffness and mass of all elements in global axes |
| `Modal_Solve.m` | Assemble, clamp nodes, solve eigenproblem (used by the verification) |
| `Beam_3D_Elemental_Stiffness_Matrix.m` | Timoshenko beam stiffness and consistent mass (local) |
| `Truss_3D_Elemental_Stiffness_Matrix.m` | Axial stiffness and mass (local) |
| `Transformation_Matrix_Gen.m` | Local axes and 12×12 rotation |
| `Geometry_Model_Parameters_Preprocessor.m` | DOF counts and `LM` |
| `Assembly_Truss.m` | Global assembly |

## Inputs

```matlab
Corners = [id x y z];          % tube ends + corners (lines only)
R    = 0.25;                   % bend radius
nArc = 16;                     % elements per bend (even -> apex is a node)
nStr = 8;                      % elements per straight segment
grpS = 1;                      % section group of straights (scalar or one per segment)
grpA = 2;                      % section group of bends     (scalar or one per bend)
```

## Section groups

Straights and bends are assigned to separate groups, so each can have its own section.

```matlab
Geometry.Group(g).Outer_Radius   % required
Geometry.Group(g).Thickness      % required
Geometry.Group(g).kflex          % optional: Iy, Iz divided by kflex (bend flexibility)
Geometry.Group(g).A / Ix / Iy / Iz / J / ky / kz   % optional overrides
```

To use different sections per bend, give `grpA` one value per bend, e.g. `grpA = [2 3]`,
and define `Geometry.Group(3)`. Same for straights with `grpS`.

`Tag(1,e)` = 1 straight / 2 bend, `Tag(2,e)` = segment or bend number, for any further
per-element control (e.g. materials: `Type(4, Tag(1,:)==2) = 2`).

Bend elements use the bend-plane normal as local z (`Vref`), so non-circular bend sections
(Iy ≠ Iz) are oriented consistently: local z = bend-plane normal.

## Notes

* Corners turning less than 0.5° are treated as straight (bend removed).
* Error if two fillets overlap or a fillet runs past a tube end.
* Use enough elements: about 2–3 per half-wave of the highest mode of interest.
* `#`-free, runs in MATLAB and Octave.
