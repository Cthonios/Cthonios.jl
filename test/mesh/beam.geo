L = 10;
n = 4;

Point(1) = {0, 0, 0};
Extrude {L, 0, 0} { Point{1}; Layers{10 * n}; }
Extrude {0, 1, 0} { Curve{1}; Layers{n}; Recombine; }
v[] = Extrude {0, 0, 1} { Surface{5}; Layers{n}; Recombine; };

Physical Volume("beam") = {v[1]};
Physical Surface("left") = {v[5]};
Physical Surface("top") = {v[4]};
