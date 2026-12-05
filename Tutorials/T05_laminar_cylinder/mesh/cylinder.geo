// Tutorial 5 -- circular cylinder (diameter D = 1, centre at the origin) for laminar vortex shedding
// usage: gmsh -2 cylinder.geo -format msh2 -o cylinder.msh
// A structured O-ring of quadrilaterals surrounds the cylinder; the rest is filled with triangles
// that are refined in the wake.
D    = 1.0;                              // cylinder diameter
If (!Exists(Rfar)) Rfar = 40.0; EndIf    // far-field radius (in diameters)
Rb   = 1.5;                              // outer radius of the structured ring
If (!Exists(Nc))   Nc   = 40;   EndIf    // cells along each quarter of the circle (4*Nc around the cylinder)
If (!Exists(Nr))   Nr   = 28;   EndIf    // cells across the ring
If (!Exists(gr))   gr   = 1.10; EndIf    // radial growth ratio in the ring (first cell about 0.007 D)
If (!Exists(hw))   hw   = 0.15; EndIf    // cell size in the wake box
hfar = 5.0;                              // cell size at the far field

c = Sqrt(0.5);
Point(1) = {0, 0, 0};
// cylinder (radius D/2) and ring boundary (radius Rb), split at +-45 and +-135 degrees
Point(2) = { 0.5*D*c,  0.5*D*c, 0};  Point(3) = {-0.5*D*c,  0.5*D*c, 0};
Point(4) = {-0.5*D*c, -0.5*D*c, 0};  Point(5) = { 0.5*D*c, -0.5*D*c, 0};
Point(6) = { Rb*c,  Rb*c, 0};        Point(7) = {-Rb*c,  Rb*c, 0};
Point(8) = {-Rb*c, -Rb*c, 0};        Point(9) = { Rb*c, -Rb*c, 0};
Circle(1) = {2, 1, 3};  Circle(2) = {3, 1, 4};  Circle(3) = {4, 1, 5};  Circle(4) = {5, 1, 2};
Circle(5) = {6, 1, 7};  Circle(6) = {7, 1, 8};  Circle(7) = {8, 1, 9};  Circle(8) = {9, 1, 6};
Line(9) = {2, 6};  Line(10) = {3, 7};  Line(11) = {4, 8};  Line(12) = {5, 9};
Curve Loop(1) = {1, 10, -5, -9};    Plane Surface(1) = {1};
Curve Loop(2) = {2, 11, -6, -10};   Plane Surface(2) = {2};
Curve Loop(3) = {3, 12, -7, -11};   Plane Surface(3) = {3};
Curve Loop(4) = {4, 9, -8, -12};    Plane Surface(4) = {4};
Transfinite Curve {1:8} = Nc + 1;
Transfinite Curve {9:12} = Nr + 1 Using Progression gr;
Transfinite Surface {1:4};
Recombine Surface {1:4};

// far field
Point(10) = { Rfar, 0, 0, hfar};  Point(11) = {0,  Rfar, 0, hfar};
Point(12) = {-Rfar, 0, 0, hfar};  Point(13) = {0, -Rfar, 0, hfar};
Circle(13) = {10, 1, 11};  Circle(14) = {11, 1, 12};  Circle(15) = {12, 1, 13};  Circle(16) = {13, 1, 10};
Curve Loop(5) = {13, 14, 15, 16};
Curve Loop(6) = {5, 6, 7, 8};
Plane Surface(5) = {5, 6};

// cell size of the triangles: fine box around the cylinder and the wake, then smooth growth
Field[1] = Box;
Field[1].XMin = -2.0;  Field[1].XMax = 22.0;  Field[1].YMin = -2.2;  Field[1].YMax = 2.2;
Field[1].VIn = hw;     Field[1].VOut = hfar;  Field[1].Thickness = 25.0;
Field[2] = Distance;   Field[2].CurvesList = {5, 6, 7, 8};  Field[2].Sampling = 200;
Field[3] = Threshold;  Field[3].InField = 2;
Field[3].SizeMin = 2*Pi*Rb/(4*Nc);  Field[3].SizeMax = hfar;  Field[3].DistMin = 0.0;  Field[3].DistMax = 38.5;
Field[4] = Min;        Field[4].FieldsList = {1, 3};
Background Field = 4;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 6;                      // Frontal-Delaunay
Mesh.Smoothing = 3;

Physical Curve("wall_cylinder") = {1, 2, 3, 4};
Physical Curve("farfield") = {13, 14, 15, 16};
Physical Surface("fluid") = {1, 2, 3, 4, 5};
