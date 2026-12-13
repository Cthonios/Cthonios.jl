// Two half rings facing each other, each with a structured mesh of linear
// triangles. The interface is non-conforming.
SetFactory("OpenCASCADE");
radius = 1.5;         // radius of the center line
half_width = 0.07;
top = 3.2;            // height of the feet of the upper arch
nr[] = {5, 6};        // elements per arch through the thickness
nt[] = {74, 75};      // elements per arch along the arc

For i In {0:1}
  p = 4 * i;
  y = i * top;
  Circle(p + 1) = {0, y, 0, radius + half_width, i * Pi, (i + 1) * Pi};
  Circle(p + 2) = {0, y, 0, radius - half_width, i * Pi, (i + 1) * Pi};
  a[] = PointsOf{ Curve{p + 1}; };
  b[] = PointsOf{ Curve{p + 2}; };
  Line(p + 3) = {a[0], b[0]};
  Line(p + 4) = {a[1], b[1]};
  Curve Loop(i + 1) = {p + 1, p + 4, -(p + 2), -(p + 3)};
  Plane Surface(i + 1) = {i + 1};
  Transfinite Curve {p + 1, p + 2} = nt[i] + 1;
  Transfinite Curve {p + 3, p + 4} = nr[i] + 1;
  Transfinite Surface {i + 1};
EndFor

Physical Surface("lower", 1) = {1};
Physical Surface("upper", 2) = {2};

Physical Curve("lower_feet", 1)  = {3, 4};
Physical Curve("upper_feet", 2)  = {7, 8};
Physical Curve("lower_outer", 3) = {1};
Physical Curve("upper_outer", 4) = {5};

Mesh.ElementOrder = 1;
