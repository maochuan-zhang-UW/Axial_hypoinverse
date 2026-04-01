# Axial_hypoinverse

A MATLAB wrapper around the USGS **Hypoinverse** earthquake location code, configured for Axial Seamount (OOI network, Oregon coast). Includes Fortran source files, MATLAB interface, and the Axial-specific 1D velocity model and station definitions.

---

## Contents

```
hypomat_2019_unix/
  hypoinverse_unix.m      % Main MATLAB function — locates a single earthquake
  hypoforward.m           % Forward travel-time prediction only (no inversion)
  destructure_control.m   % Parses control parameter structure
  structure_loc.m         % Converts 19-element loc vector to named fields
  make_hypomat.m          % Compilation script (run once per machine)
  HYPCOM.                 % Fortran COMMON block header (required for compilation)
  hypoinv_unix.f          % Main Hypoinverse Fortran source
  hybda.f hyloc.f hylst.f hypoinput.f
  hysol_newsvd.f svd.f hytrh.f
  prctrl.f prstat.f prvel.f
  epoch2moda.f moda2epoch.f

axial/
  axial_velocityScience.m          % Axial Seamount 1D Vp/Vs velocity model
  axial_stationsNewOrder.m         % 8 OOI broadband station coordinates
  AX3D_2L_1_14_average_1D_velocity_profile_caldera.zv  % Velocity profile data (Arnulf et al.)
```

---

## Setup

### 1. Compile the Fortran executable (required on each new machine)

In MATLAB, navigate to `hypomat_2019_unix/` and run:

```matlab
cd hypomat_2019_unix
make_hypomat
```

This calls `gcc` to compile all Fortran sources into the `hypoinv_unix` executable. Requires **gcc** installed (comes with Xcode Command Line Tools on Mac):

```bash
xcode-select --install
```

### 2. Add to MATLAB path

```matlab
addpath('/path/to/Axial_hypoinverse/hypomat_2019_unix')
addpath('/path/to/Axial_hypoinverse/axial')
```

---

## Usage

```matlab
% Load station geometry
station = axial_stationsNewOrder();

% Build stat matrix [id lon lat] for each station you have picks for
stat = [[station.id]' [station.lon]' [station.lat]'];

% Load Axial velocity model
velmod = axial_velocityScience();

% Build tobs matrix [station_id  P_or_S  arrival_time  weight]
% P_or_S: 1 = P-wave, 2 = S-wave
% arrival_time: seconds since some reference epoch
% weight: 0 = full weight (0–4 scale, 4 = zero weight)
tobs = [
  1   1   3601.23   0;   % station 1, P-wave
  2   1   3601.45   0;   % station 2, P-wave
  1   2   3601.89   0;   % station 1, S-wave
  ...
];

% Initial trial location [lon lat depth_km]
xyztr = [-130.0  45.95  3.0];

% Locate
[loc, tpred, err3, err4] = hypoinverse_unix(stat, velmod, tobs, xyztr);

% Results
fprintf('Lon: %.4f  Lat: %.4f  Depth: %.2f km\n', loc.lon, loc.lat, loc.depth)
fprintf('RMS residual: %.3f s\n', loc.rms)
```

### Output fields (`loc` structure)

| Field | Description |
|---|---|
| `loc.lon` | Longitude (decimal degrees) |
| `loc.lat` | Latitude (decimal degrees) |
| `loc.depth` | Depth (km) |
| `loc.ot` | Origin time (seconds, same epoch as tobs) |
| `loc.rms` | RMS travel-time residual (seconds) |
| `loc.erh` | Horizontal location error (km) |
| `loc.erz` | Vertical location error (km) |
| `loc.nwr` | Number of weighted readings used |
| `loc.maxgap` | Maximum azimuthal gap (degrees) |
| `loc.status` | 0 = success; nonzero = failed |

---

## Velocity Model

`axial_velocityScience.m` builds a 1D layered Vp/Vs model for Axial Seamount:

- **Vp profile** from Arnulf et al. 3D tomography, averaged radially over the caldera
- **Vp/Vs ratio** varies with depth: 2.5 (shallow, fluid-saturated) → 1.72 (deep, hard rock)
- Layer spacing: 0.2 km, down to Moho at 7.6 km

Output is an Nx3 matrix: `[depth_to_top_of_layer  Vp  Vs]` (km/s).

---

## Station Network

`axial_stationsNewOrder.m` defines 8 OOI broadband seismometers (reordered January 2017):

| ID | Name | Lat | Lon | Depth (m) |
|---|---|---|---|---|
| 1 | AXCC1 | 45.9547 | -130.0089 | -1528 |
| 2 | AXEC1 | 45.9496 | -129.9797 | -1512 |
| 3 | AXEC2 | 45.9397 | -129.9738 | -1519 |
| 4 | AXEC3 | 45.9361 | -129.9785 | -1516 |
| 5 | AXAS1 | 45.9336 | -129.9992 | -1529 |
| 6 | AXAS2 | 45.9338 | -130.0141 | -1544 |
| 7 | AXID1 | 45.9257 | -129.9780 | -1528 |
| 8 | AXBA1 | 45.8202 | -129.7367 | -2607 |

---

## Background

Hypoinverse is the USGS standard earthquake location code (Klein, 1978/2002). This implementation is a significantly modified 1993 version:

- Passes inputs/outputs via ASCII files (no MEX compilation needed for MATLAB)
- Improved timing precision (sub-10 ms)
- SVD solver replaced with a more stable implementation (`svd.f` from HypoDD) to fix hanging issues with small datasets on modern compilers

Original MEX-based version and documentation: `hypomat.doc` (available in the parent repository).

---

## Requirements

- MATLAB (any recent version)
- gcc (for Fortran compilation via `make_hypomat.m`)
- No external MATLAB toolboxes required
