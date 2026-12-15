// Unit square with a sharp edge notch from the left edge at mid height,
// meshed with linear triangles refined along the expected crack path.
SetFactory("Built-in");
DefineConstant[
  notch_length = 0.3,   // notch depth from the left edge
  notch_width  = 0.01,  // notch opening at the left edge
  lc_coarse    = 0.08,  // element size away from the crack path
  lc_fine      = 0.01,  // element size along the crack path
  band_height  = 0.4    // height of the refined band about the notch, which
                        // holds the kinked ductile crack
];

Point(1) = {0, 0, 0, lc_coarse};
Point(2) = {1, 0, 0, lc_coarse};
Point(3) = {1, 1, 0, lc_coarse};
Point(4) = {0, 1, 0, lc_coarse};
Point(5) = {0, 0.5 + notch_width / 2, 0, lc_fine};
Point(6) = {notch_length, 0.5, 0, lc_fine};
Point(7) = {0, 0.5 - notch_width / 2, 0, lc_fine};
Line(1) = {1, 2};  // bottom edge
Line(2) = {2, 3};
Line(3) = {3, 4};  // top edge
Line(4) = {4, 5};
Line(5) = {5, 6};  // notch faces
Line(6) = {6, 7};
Line(7) = {7, 1};
Curve Loop(1) = {1, 2, 3, 4, 5, 6, 7};
Plane Surface(1) = {1};

// Recombine triangular elements into quadrilaterals
// Recombine Surface {1};
// Mesh.RecombinationAlgorithm = 1;
// Mesh.RecombineAll = 1;

Field[1] = Box;
Field[1].VIn  = lc_fine;
Field[1].VOut = lc_coarse;
Field[1].XMin = notch_length - 0.05;
Field[1].XMax = 1;
Field[1].YMin = 0.5 - band_height / 2;
Field[1].YMax = 0.5 + band_height / 2;
Field[1].Thickness = 0.1;
Background Field = 1;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;

Physical Surface("block_1", 1) = {1};
Physical Curve("bottom", 1)    = {1};
Physical Curve("top", 2)       = {3};
Physical Curve("notch", 3)     = {5, 6};

Mesh.ElementOrder = 1;

// stuff for quads
// Mesh.Algorithm = 8;  // Frontal-Delaunay for quads
// Mesh.RecombinationAlgorithm = 2;
// Mesh.RecombineAll = 1;