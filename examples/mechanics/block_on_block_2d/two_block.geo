// Two unit squares stacked in y with a small gap between them, meshed with
// linear triangles. The two blocks do not share nodes, and the mesh sizes
// differ, so the contact interface is non-conforming.
//
// FiniteElementContainers meshes this file on the fly when it is passed as
// the mesh file. To look at the mesh, or override a parameter:
//   gmsh -2 two_block.geo -setnumber lc_top 0.05 -o two_block.msh
SetFactory("Built-in");
DefineConstant[
  gap       = 1.e-5,  // initial gap between the blocks
  lc_bottom = 0.1,    // element size in the bottom block
  lc_top    = 0.08    // element size in the top block
];

// bottom block [-0.5, 0.5] x [-0.5, 0.5]
Point(1) = {-0.5, -0.5, 0, lc_bottom};
Point(2) = { 0.5, -0.5, 0, lc_bottom};
Point(3) = { 0.5,  0.5, 0, lc_bottom};
Point(4) = {-0.5,  0.5, 0, lc_bottom};
Line(1) = {1, 2};  // bottom edge
Line(2) = {2, 3};
Line(3) = {3, 4};  // top edge, the bottom block's contact surface
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// top block [-0.5, 0.5] x [0.5 + gap, 1.5 + gap]
Point(5) = {-0.5, 0.5 + gap, 0, lc_top};
Point(6) = { 0.5, 0.5 + gap, 0, lc_top};
Point(7) = { 0.5, 1.5 + gap, 0, lc_top};
Point(8) = {-0.5, 1.5 + gap, 0, lc_top};
Line(5) = {5, 6};  // bottom edge, the top block's contact surface
Line(6) = {6, 7};
Line(7) = {7, 8};  // top edge
Line(8) = {8, 5};
Curve Loop(2) = {5, 6, 7, 8};
Plane Surface(2) = {2};

Physical Surface("bottom", 1) = {1};
Physical Surface("top", 2)    = {2};

Physical Curve("bottom", 1)           = {1};
Physical Curve("top", 2)              = {7};
Physical Curve("interface_bottom", 3) = {3};
Physical Curve("interface_top", 4)    = {5};

Mesh.ElementOrder = 1;
