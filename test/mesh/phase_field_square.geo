// Unit square meshed with linear triangles for the phase field tests.
SetFactory("Built-in");
DefineConstant[
  lc = 0.2  // element size
];

Point(1) = {0, 0, 0, lc};
Point(2) = {1, 0, 0, lc};
Point(3) = {1, 1, 0, lc};
Point(4) = {0, 1, 0, lc};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Physical Surface("block_1", 1) = {1};
Physical Curve("bottom", 1)    = {1};
Physical Curve("right", 2)     = {2};
Physical Curve("top", 3)       = {3};
Physical Curve("left", 4)      = {4};
Physical Curve("boundary", 5)  = {1, 2, 3, 4};

Mesh.ElementOrder = 1;
