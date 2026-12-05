// Tutorial 7 -- shock / helium bubble, 2D channel  -0.25 <= x <= 0.25,  0 <= y <= 0.1  (metres)
// usage: gmsh -2 channel2d.geo -setnumber N 160 -format msh2 -o channel2d_160.msh
// N  = cells across the channel height (uniform square cells of size h = 0.1/N in the fine zone)
// XF = the fine zone is -XF <= x <= XF ; outside it the cells are stretched in x with ratio R
If (!Exists(N))  N  = 160;  EndIf
If (!Exists(XF)) XF = 0.15; EndIf
If (!Exists(R))  R  = 1.04; EndIf
H = 0.1;  h = H/N;  XL = 0.25;
NF = Round(2*XF/h);                                  // cells in the fine zone
LS = XL - XF;                                        // length of each stretched zone
NS = Ceil(Log(1 + LS*(R - 1)/h)/Log(R));             // cells so that the first one is not larger than h
Point(1) = {-XL, 0, 0};  Point(2) = {-XF, 0, 0};  Point(3) = {XF, 0, 0};  Point(4) = {XL, 0, 0};
Point(5) = {-XL, H, 0};  Point(6) = {-XF, H, 0};  Point(7) = {XF, H, 0};  Point(8) = {XL, H, 0};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};       // bottom
Line(4) = {5, 6};  Line(5) = {6, 7};  Line(6) = {7, 8};       // top
Line(7) = {1, 5};  Line(8) = {2, 6};  Line(9) = {3, 7};  Line(10) = {4, 8};   // vertical
Transfinite Curve {7, 8, 9, 10} = N + 1;
Transfinite Curve {2, 5} = NF + 1;
Transfinite Curve {1, 4} = NS + 1 Using Progression 1/R;      // cells grow towards x = -0.25
Transfinite Curve {3, 6} = NS + 1 Using Progression R;        // cells grow towards x = +0.25
Curve Loop(1) = {1, 8, -4, -7};   Plane Surface(1) = {1};
Curve Loop(2) = {2, 9, -5, -8};   Plane Surface(2) = {2};
Curve Loop(3) = {3, 10, -6, -9};  Plane Surface(3) = {3};
Transfinite Surface {1, 2, 3};
Recombine Surface {1, 2, 3};
// the boundary type is taken from the first word of the name
Physical Curve("inflow_postshock") = {7};             // code 1, x = -0.25 : post-shock air
Physical Curve("outflow_right")    = {10};            // code 2, x = +0.25
Physical Curve("wall_channel")     = {1, 2, 3, 4, 5, 6};   // code 4, y = 0 and y = 0.1
Physical Surface("fluid") = {1, 2, 3};
