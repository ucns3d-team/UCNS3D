# UCNS3D: time-averaged variables (3D)

What each field of the averaged output means, its units, and how to use it.

**Files:** `VOL_AVER*.vtu` (volume) and `SURF_AV*.vtu` (walls), written by `tecplot 5` (combined) and `tecplot 6`
(partitioned). Switched on with `AVERAGING` = 1 in `UCNS3D.DAT`.

## Conventions

- `<f>` is the time average of `f` over the averaging time, each step weighted by its time step.
- `f~ = <rho f>/<rho>` is the density-weighted (Favre) average. `f'' = f - f~` is the fluctuation about it.
- `f' = f - <f>` is the fluctuation about the plain (Reynolds) average.
- **Almost every field is a raw average of a product**, for example `rho_uu = <rho u u>`. Nothing is subtracted.
  Fluctuation quantities are formed afterwards; the recipes are at the end.
- **Units** are SI for a dimensional run (`r_gas` = 287.05). For a run in scaled units (free-stream velocity
  below 10, `r_gas` = 1) read the same columns with your reference density, velocity and length.
- **Viscous stress** `tau_ij = mu (du_i/dx_j + du_j/dx_i - (2/3) delta_ij du_k/dx_k)`, molecular viscosity only.
- **Heat flux** `q_j = -k dT/dx_j`, positive in the direction of decreasing temperature.
- Gradients are the cell gradients the solver uses for the viscous fluxes.
- An inviscid run has no gradients and writes sections 1 to 3 only.

## Volume file

### 1. Mean flow

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `r_mean` | `<rho>` | kg/m³ | Mean density |
| `u_mean`, `v_mean`, `w_mean` | `<rho u_i>/<rho>` | m/s | Favre-averaged velocity. This is the velocity that transports mass, momentum and energy in the mean equations |
| `p_mean` | `<p>` | Pa | Mean pressure |
| `T_mean` | `<T>` | K | Plain mean temperature |
| `u_reynolds`, `v_reynolds`, `w_reynolds` | `<u_i>` | m/s | Plain mean velocity. Its difference from the Favre velocity is the turbulent mass flux: `<u_i''> = <u_i> - u~_i = -<rho' u_i'>/<rho>` |

### 2. Reynolds stresses (already processed)

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `u_rms`, `v_rms`, `w_rms` | `sqrt(<rho u_i'' u_i''>/<rho>)` | m/s | Turbulence intensity in each direction |
| `uv`, `uw`, `wv` | `<rho u_i'' u_j''>/<rho>` | m²/s² | Turbulent shear stresses per unit density (`wv` is the v-w component) |

Turbulent kinetic energy: `k = (u_rms² + v_rms² + w_rms²)/2`.

### 3. Second moments

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `rho_uu`, `rho_vv`, `rho_ww`, `rho_uv`, `rho_uw`, `rho_vw` | `<rho u_i u_j>` | Pa | Total momentum flux. Subtracting the mean part gives the Reynolds stress `<rho> R_ij` |

### 4. Kinetic energy and energy budgets

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `rho_uuu` … `rho_www` (10) | `<rho u_i u_j u_k>` | W/m² | Third moments. They give the turbulent transport: how turbulence carries its own energy and stresses across the layer |
| `p_u`, `p_v`, `p_w` | `<p u_i>` | W/m² | Pressure-velocity correlation: pressure diffusion of kinetic energy. For an ideal gas also the turbulent heat flux, since `<rho u_i T> = <p u_i>/R` |
| `p_divu` | `<p du_k/dx_k>` | W/m³ | Pressure-dilatation: reversible exchange between kinetic and internal energy by compression. Important in shock interactions |
| `tau_xx`, `tau_yy`, `tau_zz`, `tau_xy`, `tau_xz`, `tau_yz` | `<tau_ij>` | Pa | Mean viscous stress, including the effect of viscosity fluctuations |
| `tau_u_x`, `tau_u_y`, `tau_u_z` | `<tau_ij u_i>` (j = x, y, z) | W/m² | Viscous work flux: viscous diffusion of kinetic energy, and the viscous work term of the energy equation |
| `tau_gradu` | `<tau_ij du_i/dx_j>` | W/m³ | Total viscous dissipation: kinetic energy converted to heat (aerodynamic heating). Always positive |
| `q_x`, `q_y`, `q_z` | `<-k dT/dx_j>` | W/m² | Mean molecular heat flux |
| `rho_TT` | `<rho T T>` | kg K²/m³ | Gives the temperature variance |
| `p_p` | `<p p>` | Pa² | Gives the pressure variance (acoustic loading) |
| `rho_rho` | `<rho rho>` | kg²/m⁶ | Gives the density variance |
| `rho_T` | `<rho T>` | kg K/m³ | Gives the Favre mean temperature `T~ = rho_T / r_mean` |
| `rho_uT`, `rho_vT`, `rho_wT` | `<rho u_j T>` | kg K/(m² s) | Total temperature flux. Subtracting the mean part gives the turbulent heat flux |

### 5. Turbulent heat-flux budget (see also section 7)

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `rho_uuT` … `rho_vwT` (6) | `<rho u_i u_j T>` | Pa K | Third moments: turbulent transport of the heat flux |
| `p_T` | `<p T>` | Pa K | Pressure-temperature correlation: pressure diffusion of the heat flux |
| `p_dTdx`, `p_dTdy`, `p_dTdz` | `<p dT/dx_i>` | Pa K/m | Pressure-temperature-gradient correlation, the "pressure scrambling" that destroys the heat flux. `<T dp/dx_i> = d<pT>/dx_i - <p dT/dx_i>` |
| `tau_gradT_x`, `tau_gradT_y`, `tau_gradT_z` | `<tau_ij dT/dx_j>` | Pa K/m | Viscous part of the molecular destruction of the heat flux |
| `q_gradu_x`, `q_gradu_y`, `q_gradu_z` | `<q_j du_i/dx_j>` | W/m³ | Conductive part of the molecular destruction of the heat flux |

### 6. Budgets of the individual Reynolds stresses

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `p_strain_xx` … `p_strain_yz` (6) | `<p (du_i/dx_j + du_j/dx_i)>` | W/m³ | Pressure-strain: moves energy between the stress components without changing the total, apart from its trace, which is `2 p_divu` |
| `eps_xx` … `eps_yz` (6) | `<tau_ik du_j/dx_k + tau_jk du_i/dx_k>` | W/m³ | Dissipation tensor: how much of each stress is destroyed by viscosity. Its trace is `2 tau_gradu` |
| `tau_xx_u` … `tau_yz_w` (18) | `<tau_ik u_j>` | W/m² | Viscous diffusion of each stress. `tau_xy_w` means `<tau_xy w>` |

### 7. Heat-flux diffusion, compressibility terms and temperature variance

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `tau_xx_T` … `tau_yz_T` (6) | `<tau_ij T>` | Pa K | Viscous diffusion of the turbulent heat flux |
| `q_x_u` … `q_z_w` (9) | `<q_j u_i>` | W/(m s) | Conductive diffusion of the turbulent heat flux. `q_y_w` means `<q_y w>` |
| `u_p_divu`, `v_p_divu`, `w_p_divu` | `<u_i p du_k/dx_k>` | Pa m/s² | Compression work correlated with velocity: source of heat flux where the flow is compressed (shocks, shocklets) |
| `u_tau_gradu`, `v_tau_gradu`, `w_tau_gradu` | `<u_i tau_jk du_j/dx_k>` | Pa m/s² | Viscous heating correlated with velocity: source of heat flux by aerodynamic heating |
| `rho_uTT`, `rho_vTT`, `rho_wTT` | `<rho u_j T T>` | kg K²/(m² s) | Third moments: turbulent transport of the temperature variance |
| `q_x_T`, `q_y_T`, `q_z_T` | `<q_j T>` | W K/m² | Molecular diffusion of the temperature variance |
| `q_gradT` | `<q_j dT/dx_j>` | W K/m³ | Dissipation of the temperature variance by conduction. Always negative |
| `T_p_divu` | `<T p du_k/dx_k>` | Pa K/s | Compression work correlated with temperature |
| `T_tau_gradu` | `<T tau_jk du_j/dx_k>` | Pa K/s | Viscous heating correlated with temperature |

## Surface file

| Field | Definition | Units | Meaning |
|---|---|---|---|
| `r_mean`, `u_mean`, `v_mean`, `w_mean`, `p_mean` | as in the volume file, for the cell at the wall | kg/m³, m/s, Pa | State of the first cell. `p_mean` is the mean wall pressure |
| `ssx_mean`, `ssy_mean`, `ssz_mean` | average of the instantaneous `ssx`, `ssy`, `ssz` | none | Mean wall shear stress in x, y, z as a coefficient: stress divided by `0.5 rho_inf U_inf²`. Their magnitude is the skin friction coefficient |
| `q_heat_mean` | average of the instantaneous `q_heat` | W/m² | Mean wall heat flux. Positive when heat goes from the gas into the wall |
| `p_rms` | `sqrt(<p²> - <p>²)` | Pa | Wall pressure fluctuation: unsteady loading, largest near separation and reattachment |
| `ssx_rms`, `ssy_rms`, `ssz_rms` | rms of `ssx`, `ssy`, `ssz` | none | Wall shear fluctuation. Where it exceeds the mean, the flow reverses intermittently |
| `q_heat_rms` | rms of `q_heat` | W/m² | Wall heat flux fluctuation: unsteady thermal loading |

## Post-processing

**What you need:** the last `VOL_AVER` file of the run (and `SURF_AV` for the wall), plus the gas constants `R` and
`cv = R/(gamma - 1)`. No instantaneous output is needed: every product was averaged during the run. Instantaneous
files are only for other things (spectra, two-point correlations, pictures).

**Steps:**

1. **Check the averaging.** Averaging must start after the initial transient has left (restart with averaging
   switched on from a developed flow), and run long enough that the fields stop changing. Compare two `VOL_AVER`
   files written at different times.
2. **Average in the homogeneous direction, if there is one** (span, or azimuth for an axisymmetric body). Do this
   on the stored fields, before step 3. For the azimuth, rotate vectors and tensors to cylindrical components first.
3. **Form the means and the fluctuation products** with the table below. This is algebra, cell by cell.
4. **Take gradients** of the mean fields and of the fluxes (ParaView: Gradient filter on the cell data, or a
   Python script on the VTU).
5. **Assemble the budget** from the tables that follow. The time-derivative term is zero for a statistically
   steady flow.
6. **The remainder** (left side minus right side) is the numerical dissipation of the scheme, since this is an
   implicit LES. It is a result, not an error.

The differences in step 3 subtract large numbers when the fluctuations are small. Do them in double precision.

### Means and fluctuation products

With `R = r_mean`, `U_i = u_mean, v_mean, w_mean` (Favre), `Ur_i = u_reynolds, v_reynolds, w_reynolds` (plain) and
`T~ = rho_T / R`:

| Quantity | Formula |
|---|---|
| Reynolds stress `R_ij = <rho u_i'' u_j''>` | `rho_uiuj - R U_i U_j` |
| Turbulent kinetic energy `k` | half the trace of the above, divided by `R` |
| Turbulent heat flux `F_j = <rho u_j'' T''>` | `rho_ujT - R U_j T~` |
| Temperature variance `Th = <rho T'' T''>` | `rho_TT - R T~²` |
| Pressure rms | `sqrt(p_p - p_mean²)` |
| Density rms | `sqrt(rho_rho - R²)` |
| Turbulent mass flux `<u_i''>` | `Ur_i - U_i` |
| `<T''>` | `T_mean - T~` |
| `<rho u_i'' u_j'' u_k''>` | `rho_uiujuk - U_i rho_ujuk - U_j rho_uiuk - U_k rho_uiuj + 2 R U_i U_j U_k` |
| `<rho u_i'' u_k'' T''>` | `rho_uiukT - U_i rho_ukT - U_k rho_uiT - T~ rho_uiuk + 2 R U_i U_k T~` |
| `<rho u_k'' T'' T''>` | `rho_ukTT - U_k rho_TT - 2 T~ rho_ukT + 2 R U_k T~²` |

### Reynolds-stress budget (each of the six components)

```
d(U_k R_ij)/dx_k = P_ij + T_ij + PI_ij + V_ij
```

| Term | Expression | Fields used |
|---|---|---|
| Production `P_ij` | `-R_ik dU_j/dx_k - R_jk dU_i/dx_k` | `rho_uu` …, mean velocity |
| Turbulent transport `T_ij` | `-d/dx_k <rho u_i'' u_j'' u_k''>` | `rho_uuu` … |
| All pressure terms `PI_ij` | `-d(p_ui)/dx_j - d(p_uj)/dx_i + p_strain_ij + U_i d(p_mean)/dx_j + U_j d(p_mean)/dx_i` | `p_u/v/w`, `p_strain_*`, `p_mean` |
| All viscous terms `V_ij` | `d(tau_jk_ui + tau_ik_uj)/dx_k - eps_ij - U_i d(tau_jk)/dx_k - U_j d(tau_ik)/dx_k` | `tau_*_u/v/w`, `eps_*`, `tau_*` |

`PI_ij` holds pressure diffusion, pressure-strain and the pressure part of the mass-flux term; `V_ij` holds viscous
diffusion, dissipation and the viscous part of the mass-flux term. The kinetic energy budget is half the trace.
To separate them, for example the turbulent dissipation alone: `<tau_ij' du_i'/dx_j> = tau_gradu - tau_ij dUr_i/dx_j`,
and the pressure-dilatation alone: `<p' du_k'/dx_k> = p_divu - p_mean div(Ur)`.

### Turbulent heat-flux budget (each of the three components)

```
d(U_k F_i)/dx_k = P_i + T_i + PI_i + V_i + (C_i + H_i + Q_i)/cv
```

| Term | Expression | Fields used |
|---|---|---|
| Production `P_i` | `-R_ik dT~/dx_k - F_k dU_i/dx_k` | `rho_uu` …, `rho_uT` …, means |
| Turbulent transport `T_i` | `-d/dx_k <rho u_i'' u_k'' T''>` | `rho_uuT` … |
| Pressure `PI_i` | `-d(p_T)/dx_i + p_dTdx_i + T~ d(p_mean)/dx_i` | `p_T`, `p_dTdx/y/z`, `p_mean` |
| Viscous `V_i` | `d(tau_ik_T)/dx_k - tau_gradT_i - T~ d(tau_ik)/dx_k` | `tau_*_T`, `tau_gradT_*`, `tau_*` |
| Compression `C_i` | `-(ui_p_divu - U_i p_divu)` | `u_p_divu` …, `p_divu` |
| Viscous heating `H_i` | `ui_tau_gradu - U_i tau_gradu` | `u_tau_gradu` …, `tau_gradu` |
| Conduction `Q_i` | `-d(q_k_ui)/dx_k + q_gradu_i + U_i d(q_k)/dx_k` | `q_*_u/v/w`, `q_gradu_*`, `q_*` |

### Temperature-variance budget

```
d(U_k Th)/dx_k = P + T + (2/cv) (C + H + Q)
```

| Term | Expression | Fields used |
|---|---|---|
| Production `P` | `-2 F_k dT~/dx_k` | `rho_uT` …, means |
| Turbulent transport `T` | `-d/dx_k <rho u_k'' T'' T''>` | `rho_uTT` … |
| Compression `C` | `-(T_p_divu - T~ p_divu)` | `T_p_divu`, `p_divu` |
| Viscous heating `H` | `T_tau_gradu - T~ tau_gradu` | `T_tau_gradu`, `tau_gradu` |
| Conduction `Q` | `-d(q_k_T)/dx_k + q_gradT + T~ d(q_k)/dx_k` | `q_*_T`, `q_gradT`, `q_*` |

The heat-flux and temperature-variance budgets assume a constant `cv` (ideal gas).

## Notes

- **Real gas:** `T` is the translational temperature and `q_j` the translational plus vibrational conduction. The
  mean vibrational temperature and species are written before `p_mean`.
- **Turbulence models:** modelled (eddy-viscosity) stresses are not included in `tau_ij`.
- **Restart:** all of the above is kept in `RESTARTAV.dat` (cells) and `RESTARTAV_WALL.dat` (wall faces).
