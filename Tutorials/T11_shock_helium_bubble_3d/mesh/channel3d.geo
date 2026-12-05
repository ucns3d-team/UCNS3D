// Tutorial 11 -- shock / helium bubble, 3D channel  -0.25 <= x <= 0.25,  0 <= y, z <= 0.1  (metres)
// usage: gmsh -3 channel3d.geo -setnumber N 32 -format msh2 -o channel3d_32.msh
// N   = cells across the channel (uniform cubes of size h = 0.1/N in the fine zone)
// XF1, XF2 = the fine zone is XF1 <= x <= XF2 ; outside it the cells are stretched in x with ratio R
If (!Exists(N))   N   = 32;    EndIf
If (!Exists(XF1)) XF1 = -0.12; EndIf
If (!Exists(XF2)) XF2 = 0.08;  EndIf
If (!Exists(R))   R   = 1.08;  EndIf
H = 0.1;  h = H/N;  XL = 0.25;
NF = Round((XF2 - XF1)/h);                              // cells in the fine zone
NS1 = Ceil(Log(1 + (XL + XF1)*(R - 1)/h)/Log(R));       // cells in the two stretched zones, chosen so that
NS2 = Ceil(Log(1 + (XL - XF2)*(R - 1)/h)/Log(R));       // the first cell is not larger than h
// the plane z = 0 is meshed with transfinite quadrilaterals, then extruded in z into hexahedra
Point(1) = {-XL, 0, 0};  Point(2) = {XF1, 0, 0};  Point(3) = {XF2, 0, 0};  Point(4) = {XL, 0, 0};
Point(5) = {-XL, H, 0};  Point(6) = {XF1, H, 0};  Point(7) = {XF2, H, 0};  Point(8) = {XL, H, 0};
Line(1) = {1, 2};  Line(2) = {2, 3};  Line(3) = {3, 4};
Line(4) = {5, 6};  Line(5) = {6, 7};  Line(6) = {7, 8};
Line(7) = {1, 5};  Line(8) = {2, 6};  Line(9) = {3, 7};  Line(10) = {4, 8};
Transfinite Curve {7, 8, 9, 10} = N + 1;
Transfinite Curve {2, 5} = NF + 1;
Transfinite Curve {1, 4} = NS1 + 1 Using Progression 1/R;   // cells grow towards x = -0.25
Transfinite Curve {3, 6} = NS2 + 1 Using Progression R;     // cells grow towards x = +0.25
Curve Loop(1) = {1, 8, -4, -7};   Plane Surface(1) = {1};
Curve Loop(2) = {2, 9, -5, -8};   Plane Surface(2) = {2};
Curve Loop(3) = {3, 10, -6, -9};  Plane Surface(3) = {3};
Transfinite Surface {1, 2, 3};
Recombine Surface {1, 2, 3};
e1[] = Extrude {0, 0, H} { Surface{1}; Layers{N}; Recombine; };
e2[] = Extrude {0, 0, H} { Surface{2}; Layers{N}; Recombine; };
e3[] = Extrude {0, 0, H} { Surface{3}; Layers{N}; Recombine; };
// e[0] = top surface, e[1] = volume, e[2..5] = side surfaces in the order of the curve loop
Physical Surface("inflow_postshock") = {e1[5]};                       // code 1, x = -0.25
Physical Surface("outflow_right")    = {e3[3]};                       // code 2, x = +0.25
Physical Surface("wall_channel")     = {1, 2, 3, e1[0], e2[0], e3[0],  // z = 0 and z = 0.1
                                        e1[2], e2[2], e3[2],           // y = 0
                                        e1[4], e2[4], e3[4]};          // y = 0.1
Physical Volume("fluid") = {e1[1], e2[1], e3[1]};
