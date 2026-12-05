// Tutorial 10 -- ONERA M6 wing, hybrid mesh for RANS:
//   structured triangles on the wing, prisms in the boundary layer, tetrahedra outside.
//   (QUAD = 1: quadrilaterals on the wing, hexahedra in the boundary layer, pyramids + tetrahedra outside)
// usage: gmsh -3 m6.geo -format msh2 -o m6.msh
//
// axes: x streamwise, y spanwise (symmetry plane y = 0), z up.  Units: metres.
// The stub of wing at y < 0 is a mirror image that is only there to make the boundary-layer
// extrusion direction lie exactly in the symmetry plane; its cells are not saved.

Include "section.geo";       // XS[], ZS[] : upper side of the ONERA D section; iN, iM, iT

// ------------------------------------------------------------------ parameters
If (!Exists(H1))    H1    = 1.0e-5; EndIf   // height of the first cell on the wall [m]
If (!Exists(GR))    GR    = 1.35;   EndIf   // growth ratio of the layers
If (!Exists(NLAY))  NLAY  = 22;     EndIf   // number of layers
If (!Exists(NSPAN)) NSPAN = 36;     EndIf   // cells along the span
If (!Exists(RSPAN)) RSPAN = 1.05;   EndIf   // spanwise growth from the tip to the root
If (!Exists(F))     F     = 1.0;    EndIf   // chordwise coarsening factor (2 = half the cells)
If (!Exists(HNEAR)) HNEAR = 0.030;  EndIf   // tetrahedron size next to the boundary layer [m]
If (!Exists(HFAR))  HFAR  = 2.5;    EndIf   // tetrahedron size at the far field [m]
If (!Exists(HTIP))  HTIP  = 0.006*F; EndIf  // cell size on the flat tip [m]
If (!Exists(QUAD))  QUAD  = 0;      EndIf   // 0: triangles on the wing (prisms), 1: quadrilaterals (hexahedra)
If (!Exists(RFAR))  RFAR  = 10.0;   EndIf   // distance of the far field from the wing [m]

cr = 0.8059;  b = 1.1963;  taper = 0.5625;  tanLE = Tan(30*Pi/180);   // ONERA M6 planform

// chordwise split points of each side, as fractions of the chord: nose | front | middle | rear
XF = 0.15;  XR = 0.85;
// cell sizes as fractions of the local chord
sN  = 0.0048*F;     // nose
sMU = 0.0180*F;     // middle of the upper side (shock region)
sML = 0.0260*F;     // middle of the lower side
sT  = 0.0039*F;     // trailing edge

// ------------------------------------------------------------------ sections
// width of the first spanwise cell at the root = width of the mirror stub
aTip  = b*(RSPAN - 1)/(RSPAN^NSPAN - 1);
yStub = aTip*RSPAN^(NSPAN - 1);
ys[] = {-yStub, 0, b};

// index in XS[] of the first point with x >= XF, XR
iF = 0;  iR = 0;
For i In {0:iT}
  If (XS[i] < XF) iF = i + 1; EndIf
  If (XS[i] < XR) iR = i + 1; EndIf
EndFor
key[] = {iN, iF, iR, iT};

For j In {0:2}
  y = ys[j];  c = cr*(1 - (1 - taper)*Fabs(y)/b);  x0 = Fabs(y)*tanLE;
  Point(1000*j + 1) = {x0, y, 0};                                        // leading edge
  For i In {1:iT}
    Point(1000*j + 1 + i)       = {x0 + c*XS[i], y,  c*ZS[i]};           // upper side
    Point(1000*j + 1 + i + 500) = {x0 + c*XS[i], y, -c*ZS[i]};           // lower side
  EndFor
  U = 1000*j + 1;  L = 1000*j + 501;
  // curves of the section, all running LE -> upper -> TE -> lower -> LE
  Spline(100*j + 1) = {L + iN : L + 1, U : U + iN};                      // nose
  Spline(100*j + 2) = {U + iN : U + iF};                                 // upper front
  Spline(100*j + 3) = {U + iF : U + iR};                                 // upper middle
  Spline(100*j + 4) = {U + iR : U + iT};                                 // upper rear
  Line  (100*j + 5) = {U + iT, L + iT};                                  // blunt trailing edge
  Spline(100*j + 6) = {L + iT : L + iR};                                 // lower rear
  Spline(100*j + 7) = {L + iR : L + iF};                                 // lower middle
  Spline(100*j + 8) = {L + iF : L + iN};                                 // lower front
  // first and last point of each curve
  pa[] = {L + iN, U + iN, U + iF, U + iR, U + iT, L + iT, L + iR, L + iF};
  For k In {0:7}
    PA[8*j + k] = pa[k];
  EndFor
EndFor

// number of cells and progression of a graded curve of length len, first cell s1, last cell s2
Macro Grading
  rr = (len - s1)/(len - s2);
  nn = Round(1 + Log(s2/s1)/Log(rr));
  rr = (s2/s1)^(1/(nn - 1));
Return

nNose = 2*Round(0.052/sN);
nMU = Round((XR - XF)/sMU);  nML = Round((XR - XF)/sML);
// (a macro call must stand on a line of its own)
len = XF - XS[iN];  s1 = sN;  s2 = sMU;
Call Grading;
nUF = nn;  rUF = rr;
len = XF - XS[iN];  s1 = sN;  s2 = sML;
Call Grading;
nLF = nn;  rLF = rr;
len = 1 - XR;  s1 = sMU;  s2 = sT;
Call Grading;
nUR = nn;  rUR = rr;
nLR = nUR;  rLR = rUR;      // same on the lower side: needed by the structured part of the tip
Printf("chordwise cells: nose %g, upper %g + %g + %g, lower %g + %g + %g, base 2", nNose, nUF, nMU, nUR, nLF, nML, nLR);
Printf("spanwise cells: %g, from %g m at the tip to %g m at the root", NSPAN, aTip, yStub);

For j In {0:2}
  Transfinite Curve {100*j + 1} = nNose + 1;
  Transfinite Curve {100*j + 2} = nUF + 1 Using Progression rUF;
  Transfinite Curve {100*j + 3} = nMU + 1;
  Transfinite Curve {100*j + 4} = nUR + 1 Using Progression rUR;
  Transfinite Curve {100*j + 5} = 3;
  Transfinite Curve {100*j + 6} = nLR + 1 Using Progression 1/rLR;
  Transfinite Curve {100*j + 7} = nML + 1;
  Transfinite Curve {100*j + 8} = nLF + 1 Using Progression 1/rLF;
EndFor

// ------------------------------------------------------------------ wing surfaces
wing[] = {};  stub[] = {};
For j In {0:1}
  For k In {0:7}
    Line(100*j + 11 + k) = {PA[8*j + k], PA[8*(j + 1) + k]};             // spanwise lines
    If (j == 0)
      Transfinite Curve {100*j + 11 + k} = 2;
    Else
      Transfinite Curve {100*j + 11 + k} = NSPAN + 1 Using Progression 1/RSPAN;
    EndIf
  EndFor
  For k In {0:7}
    k2 = (k + 1) % 8;
    Curve Loop(100*j + 21 + k) = {100*j + 1 + k, 100*j + 11 + k2, -(100*(j + 1) + 1 + k), -(100*j + 11 + k)};
    Surface(100*j + 21 + k) = {100*j + 21 + k};
    If (QUAD)
      Transfinite Surface {100*j + 21 + k};
      Recombine Surface {100*j + 21 + k};
    Else
      Transfinite Surface {100*j + 21 + k} Alternate;
    EndIf
    If (j == 0)
      stub[] += {100*j + 21 + k};
    Else
      wing[] += {100*j + 21 + k};
    EndIf
  EndFor
EndFor
// flat tip.  Rear part (thin): structured, two cells across the thickness.  Front part: triangles
// (prisms in the boundary layer).  The nodes of the tip edge are extruded at 45 degrees, away from the
// tip; a free triangulation of the thin rear part gives inverted prisms there.
Line(290) = {2001 + iR, 2501 + iR};
Transfinite Curve {290} = 3;
Curve Loop(300) = {201, 202, 203, 290, 207, 208};
Plane Surface(300) = {300};
Curve Loop(301) = {204, 205, 206, -290};
Plane Surface(301) = {301};
Transfinite Surface {301};
If (QUAD)
  Recombine Surface {301};
EndIf
wing[] += {300, 301};

// ------------------------------------------------------------------ boundary layer
For i In {1:NLAY}
  nl[i - 1] = 1;
  hl[i - 1] = H1*(GR^i - 1)/(GR - 1);        // cumulative height
EndFor
Printf("boundary layer: %g layers, first cell %g m, total thickness %g m", NLAY, H1, hl[NLAY - 1]);
all[] = {wing[], stub[]};
out[] = Extrude { Surface{all[]}; Layers{nl[], hl[]}; Recombine; };

// sort what the extrusion returned: for every surface  top, volume, one lateral surface per boundary curve
tops[] = {};  blvol[] = {};  symbl[] = {};  hole[] = {};
k = 0;
For s In {0 : #all[] - 1}
  bs[] = Boundary{ Surface{all[s]}; };
  nb = #bs[];
  If (s < #wing[])
    tops[] += {out[k]};  blvol[] += {out[k + 1]};
    bt[] = Boundary{ Surface{out[k]}; };
    For m In {0 : nb - 1}
      lat = out[k + 2 + m];
      bl[] = Boundary{ Surface{lat}; };
      isroot = 0;
      For q In {0 : #bl[] - 1}
        If (Fabs(bl[q]) >= 101 && Fabs(bl[q]) <= 108) isroot = 1; EndIf
      EndFor
      If (isroot)
        symbl[] += {lat};
        For q In {0 : #bl[] - 1}
          For p In {0 : #bt[] - 1}
            If (Fabs(bl[q]) == Fabs(bt[p])) hole[] += {Fabs(bl[q])}; EndIf
          EndFor
        EndFor
      EndIf
    EndFor
  EndIf
  k += 2 + nb;
EndFor
Printf("boundary-layer volumes %g, symmetry faces of the boundary layer %g, curves of the hole %g", #blvol[], #symbl[], #hole[]);

// ------------------------------------------------------------------ outer domain (box)
xa = -RFAR;  xb = RFAR + 1.2;  yb = RFAR + 1.2;  za = -RFAR;  zb = RFAR;
Point(9001) = {xa, 0, za};  Point(9002) = {xb, 0, za};  Point(9003) = {xb, 0, zb};  Point(9004) = {xa, 0, zb};
Point(9005) = {xa, yb, za}; Point(9006) = {xb, yb, za}; Point(9007) = {xb, yb, zb}; Point(9008) = {xa, yb, zb};
Line(9001) = {9001, 9002};  Line(9002) = {9002, 9003};  Line(9003) = {9003, 9004};  Line(9004) = {9004, 9001};
Line(9005) = {9005, 9006};  Line(9006) = {9006, 9007};  Line(9007) = {9007, 9008};  Line(9008) = {9008, 9005};
Line(9009) = {9001, 9005};  Line(9010) = {9002, 9006};  Line(9011) = {9003, 9007};  Line(9012) = {9004, 9008};
Curve Loop(9001) = {9001, 9002, 9003, 9004};          // symmetry plane, outer contour
Curve Loop(9000) = {hole[]};                          // ... and the hole left by the boundary layer
Plane Surface(9001) = {9001, 9000};
Curve Loop(9002) = {9005, 9006, 9007, 9008};      Plane Surface(9002) = {9002};   // y = yb
Curve Loop(9003) = {9001, 9010, -9005, -9009};    Plane Surface(9003) = {9003};   // z = za
Curve Loop(9004) = {9003, 9012, -9007, -9011};    Plane Surface(9004) = {9004};   // z = zb
Curve Loop(9005) = {9004, 9009, -9008, -9012};    Plane Surface(9005) = {9005};   // x = xa
Curve Loop(9006) = {9002, 9011, -9006, -9010};    Plane Surface(9006) = {9006};   // x = xb
Surface Loop(9001) = {tops[], 9001, 9002, 9003, 9004, 9005, 9006};
Volume(9001) = {9001};

// ------------------------------------------------------------------ mesh size outside the boundary layer
Field[1] = Distance;   Field[1].SurfacesList = {wing[]};  Field[1].Sampling = 40;
Field[2] = Threshold;  Field[2].InField = 1;
Field[2].SizeMin = HNEAR;  Field[2].SizeMax = HFAR;  Field[2].DistMin = 0.05;  Field[2].DistMax = RFAR;
Field[3] = Constant;   Field[3].SurfacesList = {300};  Field[3].VIn = HTIP;  Field[3].VOut = 1e22;   // tip cap
Field[4] = Min;        Field[4].FieldsList = {2, 3};
Background Field = 4;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 6;          // Frontal-Delaunay for the triangulated surfaces
Mesh.Algorithm3D = 1;        // Delaunay
If (QUAD)
  // Gmsh puts a pyramid on every quadrilateral at the top of the boundary layer.  The tetrahedron
  // optimisers cannot be used then (Gmsh 4.15 leaves overlapping cells), so the tetrahedra stay poor.
  Mesh.Optimize = 0;
Else
  Mesh.Optimize = 1;  Mesh.OptimizeNetgen = 1;
EndIf
Mesh.Smoothing = 0;         // keep the structured triangles of the wing where they are
Mesh.ElementOrder = 1;

// ------------------------------------------------------------------ physical groups (names give the UCNS3D boundary codes)
Physical Surface("wall_wing")      = {wing[]};
Physical Surface("symmetry")       = {9001, symbl[]};
Physical Surface("farfield")       = {9002, 9003, 9004, 9005, 9006};
Physical Volume("fluid")           = {9001, blvol[]};
