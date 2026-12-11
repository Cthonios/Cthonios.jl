// Plane strain Hertz contact of an elastic cylinder of radius R on a rigid
// plane. Only the half x >= 0 is modeled; x = 0 is a symmetry plane. The
// quarter disk is centered at (0, R) and touches the plane y = 0 at the
// origin, where the mesh is refined.
//
// FiniteElementContainers meshes this file on the fly when it is passed as
// the mesh file. To look at the mesh, or override a parameter:
//   gmsh -2 quarter_disk.geo -setnumber lc_min 0.0025 -o quarter_disk.msh
SetFactory("Built-in");
DefineConstant[
  R      = 1.0,     // radius
  lc_min = 0.005,   // element size at the contact
  lc_max = 0.1,     // element size far from the contact
  r_fine = 0.2,     // radius of the uniformly refined region
  r_grow = 0.5      // distance over which the size grows to lc_max
];

Point(1) = {0, 0, 0, lc_min};
Point(2) = {0, R, 0, lc_max};
Point(3) = {R, R, 0, lc_max};
Circle(1) = {1, 2, 3};  // arc, the contact surface
Line(2) = {3, 2};       // top, loaded edge
Line(3) = {2, 1};       // symmetry plane
Curve Loop(1) = {1, 2, 3};
Plane Surface(1) = {1};

// refinement around the contact point
Field[1] = Distance;
Field[1].PointsList = {1};
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = lc_min;
Field[2].SizeMax = lc_max;
Field[2].DistMin = r_fine;
Field[2].DistMax = r_fine + r_grow;
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;

Physical Surface("disk", 1) = {1};
Physical Curve("arc", 1)      = {1};
Physical Curve("top", 2)      = {2};
Physical Curve("symmetry", 3) = {3};

Mesh.ElementOrder = 1;
