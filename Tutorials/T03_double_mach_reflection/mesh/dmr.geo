// Tutorial 3 -- double Mach reflection: rectangle 4 x 1, uniform quadrilaterals
// usage: gmsh -2 dmr.geo -setnumber N 240 -format msh2 -o dmr_240.msh
// N = cells per unit length (must be a multiple of 6 so that a node falls on x = 1/6)
If (!Exists(N)) N = 240; EndIf
x0 = 1.0/6.0;                                  // the reflecting wall starts here
Point(1) = {0, 0, 0};  Point(2) = {x0, 0, 0};  Point(3) = {4, 0, 0};
Point(4) = {4, 1, 0};  Point(5) = {0, 1, 0};
Line(1) = {1, 2};      // bottom, x < 1/6 : post-shock state
Line(2) = {2, 3};      // bottom, x > 1/6 : reflecting wall
Line(3) = {3, 4};      // right
Line(4) = {4, 5};      // top
Line(5) = {5, 1};      // left
Transfinite Curve {1} = N/6 + 1;
Transfinite Curve {2} = 4*N - N/6 + 1;
Transfinite Curve {4} = 4*N + 1;
Transfinite Curve {3, 5} = N + 1;
Curve Loop(1) = {1, 2, 3, 4, 5};
Plane Surface(1) = {1};
Transfinite Surface {1} = {1, 3, 4, 5};        // four corners; point 2 lies on the bottom side
Recombine Surface {1};
// the boundary type is taken from the first word of the name
Physical Curve("inflow_postshock") = {5, 1};   // code 1: state of line 18 of UCNS3D.DAT
Physical Curve("wall_ramp")        = {2};      // code 4: reflecting wall
Physical Curve("outflow_right")    = {3};      // code 2: extrapolation
Physical Curve("symmetry_top")     = {4};      // code 3: for initial condition 102 the code imposes the exact moving shock here
Physical Surface("fluid") = {1};
