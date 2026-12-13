// A stack of four unit blocks separated by small gaps, each with a
// structured mesh of linear triangles. The interfaces are non-conforming.
SetFactory("Built-in");
gap = 1.e-7;
nx[] = {13, 15, 14, 15};  // elements per block in x
ny[] = {14, 15, 13, 14};  // elements per block in y

For i In {0:3}
  y = i * (1. + gap);
  p = 4 * i;
  Point(p + 1) = {0, y,     0};
  Point(p + 2) = {1, y,     0};
  Point(p + 3) = {1, y + 1, 0};
  Point(p + 4) = {0, y + 1, 0};
  Line(p + 1) = {p + 1, p + 2};
  Line(p + 2) = {p + 2, p + 3};
  Line(p + 3) = {p + 3, p + 4};
  Line(p + 4) = {p + 4, p + 1};
  Curve Loop(i + 1) = {p + 1, p + 2, p + 3, p + 4};
  Plane Surface(i + 1) = {i + 1};
  Transfinite Curve {p + 1, p + 3} = nx[i] + 1;
  Transfinite Curve {p + 2, p + 4} = ny[i] + 1;
  Transfinite Surface {i + 1} = {p + 1, p + 2, p + 3, p + 4} Right;
  Physical Surface(Sprintf("block_%g", i + 1), i + 1) = {i + 1};
  Physical Curve(Sprintf("bottom_%g", i + 1), 2 * i + 1) = {p + 1};
  Physical Curve(Sprintf("top_%g", i + 1), 2 * i + 2) = {p + 3};
EndFor

Mesh.ElementOrder = 1;
