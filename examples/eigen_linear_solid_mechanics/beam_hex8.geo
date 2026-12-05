// Structured HEX8 box / beam, SI units. Override from the command line, e.g.
//   gmsh -3 beam_hex8.geo -setnumber nx 80 -o beam.msh
SetFactory("Built-in");
// Test 1
DefineConstant[ L = 1.0, w = 0.03, h = 0.02, nx = 160, ny = 4, nz = 4 ];
// Test 2
// DefineConstant[ L = 1.0, w = 0.8, h = 0.6, nx = 20, ny = 16, nz = 12 ];

Point(1) = {0, 0, 0};
Point(2) = {0, w, 0};
Point(3) = {0, w, h};
Point(4) = {0, 0, h};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Transfinite Curve{1, 3} = ny + 1;
Transfinite Curve{2, 4} = nz + 1;
Transfinite Surface{1};
Recombine Surface{1};

// out[0] = x=L face, out[1] = volume, out[2..5] = faces swept from lines 1..4
out[] = Extrude {L, 0, 0} { Surface{1}; Layers{nx}; Recombine; };

Physical Surface("xmin", 1) = {1};
Physical Surface("xmax", 2) = {out[0]};
Physical Surface("ymin", 3) = {out[5]};
Physical Surface("ymax", 4) = {out[3]};
Physical Surface("zmin", 5) = {out[2]};
Physical Surface("zmax", 6) = {out[4]};
Physical Volume("body", 7)  = {out[1]};

Mesh.ElementOrder = 1;
