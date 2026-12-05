// Tutorial 6 -- structured C-mesh around the NACA 0012 aerofoil (sharp trailing edge, chord = 1)
// usage: gmsh -2 naca0012_c.geo -format msh2 -o naca0012_c.msh
//
// The aerofoil is described by the mesh nodes themselves: Na straight segments per side, one cell each.
// Every aerofoil node is connected to a far-field node that lies at distance R along the local normal,
// so that the grid lines are straight and leave the wall at right angles.  Two more blocks cover the wake.
If (!Exists(Na))  Na  = 100;    EndIf   // cells along each side of the aerofoil
If (!Exists(Nw))  Nw  = 56;     EndIf   // cells along the wake, trailing edge to outflow
If (!Exists(Nn))  Nn  = 84;     EndIf   // cells from the wall to the far field
If (!Exists(R))   R   = 100.0;  EndIf   // distance of the far field from the aerofoil (chords)
If (!Exists(h0))  h0  = 5.0e-6; EndIf   // height of the first cell on the wall
If (!Exists(hte)) hte = 2.0e-3; EndIf   // length of the first wake cell behind the trailing edge
hout = 2.0e-2;                          // height of the first cell next to the wake line at the outflow

// --- aerofoil nodes.  x = t^2 keeps the leading edge smooth; t(s) is a cubic that puts short cells
//     at the leading edge (dt/ds = 0.8) and very short ones at the trailing edge (dt/ds = 0.1)
c0 = 0.594689181; a0 = 0.298222773; a1 = -0.127125232; a2 = -0.357907906; a3 = 0.291984971; a4 = -0.105174606;
For i In {0:Na}
  s  = i/Na;
  t  = 0.8*(s^3 - 2*s^2 + s) + (3*s^2 - 2*s^3) + 0.1*(s^3 - s^2);
  x  = t^2;
  y  = c0*(a0*t + a1*t^2 + a2*t^4 + a3*t^6 + a4*t^8);
  dx = 2*t;                                              // tangent (dx, dy) with respect to t
  dy = c0*(a0 + 2*a1*t + 4*a2*t^3 + 6*a3*t^5 + 8*a4*t^7);
  nx = -dy;  ny = dx;                                    // outward normal
  nn = Sqrt(nx^2 + ny^2);  nx = nx/nn;  ny = ny/nn;
  Point(1000 + i) = {x, y, 0};                           // upper side
  Point(3000 + i) = {x + R*nx, y + R*ny, 0};             // far field, upper
  If (i > 0)
    Point(4000 + i) = {x + R*nx, -y - R*ny, 0};          // far field, lower
  EndIf
  If (i > 0 && i < Na)
    Point(2000 + i) = {x, -y, 0};                        // lower side
  EndIf
EndFor
le = 1000;  te = 1000 + Na;
For i In {0:Na-1}
  Line(1000 + i) = {1000 + i, 1001 + i};                 // aerofoil, upper
  Line(3000 + i) = {3000 + i, 3001 + i};                 // far field, upper
EndFor
Line(2000) = {le, 2001};  Line(4000) = {3000, 4001};
For i In {1:Na-2}
  Line(2000 + i) = {2000 + i, 2001 + i};                 // aerofoil, lower
EndFor
Line(2000 + Na - 1) = {2000 + Na - 1, te};
For i In {1:Na-1}
  Line(4000 + i) = {4000 + i, 4001 + i};                 // far field, lower
EndFor

// --- wake
ytop = y + R*ny;                      // height of the far-field point that belongs to the trailing edge
Point(5) = {1 + R, 0, 0};  Point(6) = {1 + R, ytop, 0};  Point(7) = {1 + R, -ytop, 0};
Line(1) = {le, 3000};                 // leading edge -> far field
Line(2) = {te, 3000 + Na};            // trailing edge -> top
Line(3) = {te, 4000 + Na};            // trailing edge -> bottom
Line(4) = {te, 5};                    // wake line
Line(5) = {3000 + Na, 6};  Line(6) = {4000 + Na, 7};     // top and bottom of the wake blocks
Line(7) = {5, 6};          Line(8) = {5, 7};             // outflow

// --- node distributions
Transfinite Curve {1000:1000+Na-1, 2000:2000+Na-1, 3000:3000+Na-1, 4000:4000+Na-1} = 2;
// growth ratio q of a geometric progression of n cells with first cell a and total length R:
// fixed-point iteration of  q = (1 + R (q - 1) / a)^(1/n)
q = 1.5;  For k In {1:60}  q = (1 + R*(q - 1)/h0)^(1/Nn);    EndFor
Printf("wall-normal growth ratio  %g", q);
Transfinite Curve {1, 2, 3} = Nn + 1 Using Progression q;
q = 1.5;  For k In {1:60}  q = (1 + R*(q - 1)/hout)^(1/Nn);  EndFor
Printf("outflow growth ratio      %g", q);
Transfinite Curve {7, 8} = Nn + 1 Using Progression q;
q = 1.5;  For k In {1:60}  q = (1 + R*(q - 1)/hte)^(1/Nw);   EndFor
Printf("wake growth ratio         %g", q);
Transfinite Curve {4, 5, 6} = Nw + 1 Using Progression q;   // same on the wake line, top and bottom: vertical grid lines

// --- the four blocks
Curve Loop(1) = {1000:1000+Na-1, 2, -(3000+Na-1):-3000, -1};   Plane Surface(1) = {1};
Curve Loop(2) = {2000:2000+Na-1, 3, -(4000+Na-1):-4000, -1};   Plane Surface(2) = {2};
Curve Loop(3) = {4, 7, -5, -2};                                 Plane Surface(3) = {3};
Curve Loop(4) = {4, 8, -6, -3};                                 Plane Surface(4) = {4};
Transfinite Surface {1} = {le, te, 3000 + Na, 3000};
Transfinite Surface {2} = {le, te, 4000 + Na, 3000};
Transfinite Surface {3} = {te, 5, 6, 3000 + Na};
Transfinite Surface {4} = {te, 5, 7, 4000 + Na};
Recombine Surface {1:4};

Physical Curve("wall_aerofoil") = {1000:1000+Na-1, 2000:2000+Na-1};
Physical Curve("farfield") = {3000:3000+Na-1, 4000:4000+Na-1, 5, 6, 7, 8};
Physical Surface("fluid") = {1:4};
