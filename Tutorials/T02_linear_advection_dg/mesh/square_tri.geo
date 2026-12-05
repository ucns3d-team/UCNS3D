// Tutorial 2 -- (same mesh as Tutorial 1) periodic unit square, unstructured triangles
// usage: gmsh -2 square_tri.geo -setnumber N 32 -format msh2 -o square_tri_32.msh
If (!Exists(N)) N = 32; EndIf          // number of edges per side
h = 1.0/N;
Point(1) = {0, 0, 0, h};  Point(2) = {1, 0, 0, h};
Point(3) = {1, 1, 0, h};  Point(4) = {0, 1, 0, h};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {4, 1};
// the nodes of opposite sides must match for periodic boundaries
Periodic Curve {2} = {-4} Translate {1, 0, 0};
Periodic Curve {3} = {-1} Translate {0, 1, 0};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Physical Curve("periodic") = {1, 2, 3, 4};
Physical Surface("fluid") = {1};
