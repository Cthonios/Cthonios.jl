// Plane strain Hertz contact: an elastic cylinder of radius R pressed onto an
// elastic block. Only the half x >= 0 is modeled; x = 0 is a symmetry plane.
//
//   indenter: quarter disk centered at (0, R + gap), touching the block at
//             (0, gap), loaded through its flat top edge
//   block:    [0, W] x [-H, 0], large compared with the contact width so it
//             behaves as a half-space
//
// The two bodies do not share nodes. The mesh is refined around the initial
// contact point, where the contact width is resolved by about 20 elements.
//
// FiniteElementContainers meshes this file on the fly when it is passed as
// the mesh file. To look at the mesh, or override a parameter:
//   gmsh -2 hertz_cylinder.geo -setnumber lc_min 0.0025 -o hertz_cylinder.msh
SetFactory("Built-in");
DefineConstant[
  R      = 1.0,     // indenter radius
  W      = 6.0,     // block half-width
  H      = 6.0,     // block height
  gap    = 1.e-6,   // initial gap between the bodies
  lc_min = 0.005,   // element size at the contact
  lc_max = 0.5,     // element size far from the contact
  r_fine = 0.25,    // radius of the uniformly refined region
  r_grow = 2.0      // distance over which the size grows to lc_max
];

// block
Point(1) = {0, -H, 0, lc_max};
Point(2) = {W, -H, 0, lc_max};
Point(3) = {W,  0, 0, lc_max};
Point(4) = {0,  0, 0, lc_min};
Line(1) = {1, 2};  // bottom
Line(2) = {2, 3};  // right
Line(3) = {3, 4};  // top, the block's contact surface
Line(4) = {4, 1};  // symmetry plane
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// indenter
Point(5) = {0, gap,     0, lc_min};
Point(6) = {0, R + gap, 0, lc_max};
Point(7) = {R, R + gap, 0, lc_max};
Circle(5) = {5, 6, 7};  // arc, the indenter's contact surface
Line(6) = {7, 6};       // top, loaded edge
Line(7) = {6, 5};       // symmetry plane
Curve Loop(2) = {5, 6, 7};
Plane Surface(2) = {2};

// refinement around the contact point
Field[1] = Distance;
Field[1].PointsList = {4, 5};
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

Physical Surface("block", 1)    = {1};
Physical Surface("indenter", 2) = {2};

Physical Curve("block_bottom", 1)      = {1};
Physical Curve("block_top", 2)         = {3};
Physical Curve("block_symmetry", 3)    = {4};
Physical Curve("indenter_arc", 4)      = {5};
Physical Curve("indenter_top", 5)      = {6};
Physical Curve("indenter_symmetry", 6) = {7};

Mesh.ElementOrder = 1;
