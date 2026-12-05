// Tutorial 8 -- supersonic compression ramp (flat plate + ramp), structured quadrilaterals
// usage: gmsh -2 ramp.geo -setnumber ALPHA 20 -format msh2 -o ramp_20.msh
// Lengths in metres. The plate leading edge is at x = 0, the corner at x = L.
If (!Exists(ALPHA)) ALPHA = 20;   EndIf   // ramp angle [deg]
If (!Exists(L))     L     = 2.4;  EndIf   // plate length (sets the boundary-layer thickness at the corner)
If (!Exists(LR))    LR    = 0.20; EndIf   // ramp length along the surface
If (!Exists(H))     H     = 0.25; EndIf   // domain height
If (!Exists(DX))    DX    = 1.0e-3; EndIf // streamwise spacing in the interaction region
If (!Exists(DY))    DY    = 2.5e-6; EndIf // height of the first cell on the wall
LS  = 0.10;    // slip strip ahead of the leading edge
LA  = 0.25;    // leading-edge block: DX -> DXM
LC  = 0.25;    // approach block: DXM -> DX
LD  = 0.10;    // fine block ahead of the corner
DXM = 20*DX;   // spacing in the middle of the plate
DXI = 10*DX;   // spacing at the inlet
Y1  = 0.002;   // top of the inner (wall) layer
DY1 = 2.0e-4;  // cell height at the top of the inner layer
DYT = 12.0e-3; // cell height at the top boundary
a = ALPHA*Pi/180;

// x stations and wall height at each station
x[] = {-LS, 0, LA, L-LC-LD, L-LD, L, L+LR*Cos(a)};
yw[] = {0, 0, 0, 0, 0, 0, LR*Sin(a)};
For i In {0:6}
  Point(1+i)  = {x[i], yw[i], 0};
  Point(11+i) = {x[i], yw[i]+Y1, 0};
  Point(21+i) = {x[i], H, 0};
EndFor
For i In {0:5}
  Line(1+i)  = {1+i, 2+i};     // wall line
  Line(11+i) = {11+i, 12+i};   // top of the inner layer
  Line(21+i) = {21+i, 22+i};   // top boundary
EndFor
For i In {0:6}
  Line(31+i) = {1+i, 11+i};    // inner layer, wall-normal
  Line(41+i) = {11+i, 21+i};   // outer layer, wall-normal
EndFor

// number of cells and ratio of a geometric distribution from h0 to h1 over a length s
Macro Geom
  r = (s - h0)/(s - h1);
  n = Round(Log(h1/h0)/Log(r)) + 1;
Return

// streamwise distributions (the same on the three horizontal lines of a block)
s = LS; h0 = DXI; h1 = DX;  
Call Geom;
Transfinite Curve {1, 11, 21} = n+1 Using Progression r;
s = LA; h0 = DX;  h1 = DXM; 
Call Geom;
Transfinite Curve {2, 12, 22} = n+1 Using Progression r;
Transfinite Curve {3, 13, 23} = Round((L-LC-LD-LA)/DXM)+1;
s = LC; h0 = DXM; h1 = DX;  
Call Geom;
Transfinite Curve {4, 14, 24} = n+1 Using Progression r;
Transfinite Curve {5, 15, 25} = Round(LD/DX)+1;
Transfinite Curve {6, 16, 26} = Round(LR/DX)+1;
// wall-normal distributions
s = Y1;   h0 = DY;  h1 = DY1; 
Call Geom;
Transfinite Curve {31:37} = n+1 Using Progression r;
s = H-Y1; h0 = 1.1*DY1; h1 = DYT; 
Call Geom;
Transfinite Curve {41:47} = n+1 Using Progression r;

For i In {0:5}
  Curve Loop(1+i)  = {1+i, 32+i, -(11+i), -(31+i)};   Plane Surface(1+i)  = {1+i};
  Curve Loop(11+i) = {11+i, 42+i, -(21+i), -(41+i)};  Plane Surface(11+i) = {11+i};
EndFor
Transfinite Surface {1:6, 11:16};
Recombine Surface {1:6, 11:16};

Physical Curve("inflow")   = {31, 41};
Physical Curve("slip")     = {1};
Physical Curve("wall")     = {2:6};
Physical Curve("outflow")  = {37, 47, 21:26};
Physical Surface("fluid")  = {1:6, 11:16};
