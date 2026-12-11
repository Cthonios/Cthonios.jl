// Two unit cubes stacked in y with a small gap between them, meshed with
// linear hexahedra. The two blocks do not share nodes, and the element
// counts differ, so the contact interface is non-conforming.
//
// FiniteElementContainers meshes this file on the fly when it is passed as
// the mesh file. To look at the mesh, or override a parameter:
//   gmsh -3 two_block.geo -setnumber n_top 9 -o two_block.msh
SetFactory("Built-in");
DefineConstant[
  gap      = 1.e-5,  // initial gap between the blocks
  n_bottom = 6,      // elements per edge in the bottom block
  n_top    = 7       // elements per edge in the top block
];

// Each block is a square in x-y extruded in z. Of the extrusion output,
// out[1] is the volume and out[2..5] are the faces swept by the square's
// edges, in order: y = y0, x = +0.5, y = y0 + 1, x = -0.5.
Macro MakeBlock
  p = newp;
  Point(p)     = {-0.5, y0,      -0.5};
  Point(p + 1) = { 0.5, y0,      -0.5};
  Point(p + 2) = { 0.5, y0 + 1., -0.5};
  Point(p + 3) = {-0.5, y0 + 1., -0.5};
  c = newc;
  Line(c)     = {p, p + 1};
  Line(c + 1) = {p + 1, p + 2};
  Line(c + 2) = {p + 2, p + 3};
  Line(c + 3) = {p + 3, p};
  cl = newcl;
  Curve Loop(cl) = {c, c + 1, c + 2, c + 3};
  s = news;
  Plane Surface(s) = {cl};
  Transfinite Curve{c, c + 1, c + 2, c + 3} = n + 1;
  Transfinite Surface{s};
  Recombine Surface{s};
  out[] = Extrude {0, 0, 1} { Surface{s}; Layers{n}; Recombine; };
Return

// bottom block [-0.5, 0.5] x [-0.5, 0.5] x [-0.5, 0.5]
y0 = -0.5; n = n_bottom;
Call MakeBlock;
bottom[] = out[];

// top block [-0.5, 0.5] x [0.5 + gap, 1.5 + gap] x [-0.5, 0.5]
y0 = 0.5 + gap; n = n_top;
Call MakeBlock;
top[] = out[];

Physical Volume("bottom", 1) = {bottom[1]};
Physical Volume("top", 2)    = {top[1]};

Physical Surface("bottom", 1)           = {bottom[2]};  // y = -0.5
Physical Surface("top", 2)              = {top[4]};     // y = 1.5 + gap
Physical Surface("interface_bottom", 3) = {bottom[4]};  // y = 0.5
Physical Surface("interface_top", 4)    = {top[2]};     // y = 0.5 + gap

Mesh.ElementOrder = 1;
