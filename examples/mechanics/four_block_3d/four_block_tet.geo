// A stack of four unit cubes in y separated by small gaps, each with a
// structured mesh of linear tetrahedra. The interfaces are non-conforming.
// All diagonals lean the same way, as in ../optimism_contact/four_body.geo, so
// unlike four_block.geo the mesh is not symmetric and lets the stack buckle.
SetFactory("Built-in");
gap = 1.e-7;
nx[] = {12, 13, 12, 13};  // elements per block in x and z
ny[] = {12, 12, 12, 12};  // elements per block in y

For i In {0:3}
  y = i * (1. + gap);
  p = newp;
  Point(p)     = {0, y,     0};
  Point(p + 1) = {1, y,     0};
  Point(p + 2) = {1, y + 1, 0};
  Point(p + 3) = {0, y + 1, 0};
  c = newc;
  Line(c)     = {p, p + 1};
  Line(c + 1) = {p + 1, p + 2};
  Line(c + 2) = {p + 2, p + 3};
  Line(c + 3) = {p + 3, p};
  cl = newcl;
  Curve Loop(cl) = {c, c + 1, c + 2, c + 3};
  s = news;
  Plane Surface(s) = {cl};
  Transfinite Curve {c, c + 2} = nx[i] + 1;
  Transfinite Curve {c + 1, c + 3} = ny[i] + 1;
  Transfinite Surface {s} = {p, p + 1, p + 2, p + 3} Right;
  // out[1] is the volume, out[2..5] the faces swept by the four lines
  out[] = Extrude {0, 0, 1} { Surface{s}; Layers{nx[i]}; };
  Physical Volume(Sprintf("block_%g", i + 1), i + 1) = {out[1]};
  Physical Surface(Sprintf("bottom_%g", i + 1), 2 * i + 1) = {out[2]};
  Physical Surface(Sprintf("top_%g", i + 1), 2 * i + 2) = {out[4]};
EndFor

Mesh.ElementOrder = 1;
