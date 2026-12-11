// A square with a square hole punched out of it, leaving four slender walls.
// The midpoints of the left and right walls are moved inward by
// `imperfection` so the walls buckle into the hole and come into contact
// with each other. Set it to 0 for a perfect square frame.
//
// FiniteElementContainers meshes this file on the fly when it is passed as
// the mesh file. To look at the mesh, or override a parameter:
//   gmsh -2 square_frame.geo -setnumber thickness 0.04 -o square_frame.msh
SetFactory("Built-in");
DefineConstant[
  width        = 1.0,    // outer side length
  thickness    = 0.05,   // wall thickness
  imperfection = 0.005,  // inward offset of the side wall midpoints
  n_thickness  = 4       // elements through the wall thickness
];
lc = thickness / n_thickness;
h = 0.5 * width;
a = h - thickness;
e = imperfection;

// outer boundary, counterclockwise
Point(1) = {-h, -h, 0, lc};
Point(2) = { h, -h, 0, lc};
Point(3) = { h - e, 0, 0, lc};
Point(4) = { h,  h, 0, lc};
Point(5) = {-h,  h, 0, lc};
Point(6) = {-h + e, 0, 0, lc};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 5};
Line(5) = {5, 6};
Line(6) = {6, 1};
Curve Loop(1) = {1, 2, 3, 4, 5, 6};

// hole
Point(11) = {-a, -a, 0, lc};
Point(12) = { a, -a, 0, lc};
Point(13) = { a - e, 0, 0, lc};
Point(14) = { a,  a, 0, lc};
Point(15) = {-a,  a, 0, lc};
Point(16) = {-a + e, 0, 0, lc};
Line(11) = {11, 12};
Line(12) = {12, 13};
Line(13) = {13, 14};
Line(14) = {14, 15};
Line(15) = {15, 16};
Line(16) = {16, 11};
Curve Loop(2) = {11, 12, 13, 14, 15, 16};

Plane Surface(1) = {1, 2};

Physical Surface("frame", 1) = {1};
Physical Curve("bottom", 1) = {1};
Physical Curve("top", 2) = {4};
// every boundary curve, the surface for self contact
Physical Curve("boundary", 3) = {1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16};

// all quadrilaterals
Mesh.ElementOrder = 1;
Mesh.Algorithm = 8;
Mesh.RecombineAll = 1;
Mesh.RecombinationAlgorithm = 1;
