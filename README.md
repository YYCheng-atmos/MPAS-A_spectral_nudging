# MPAS-A spectral nudging for MPAS v8.4.2

This branch ports [Yiyuan Cheng's spectralnug v1.1 patch plus the coefficient module](https://github.com/YYCheng-atmos/MPAS-A_spectral_nudging/commit/ab291d4199a2b2f2d5debc3de131fc768009a44e) from MPAS-A v8.2.2 to [MPAS v8.4.2](https://github.com/MPAS-Dev/MPAS-Model/releases/tag/v8.4.2). It preserves the original FDDA analysis nudging by Bullock Jr. et al. (2018) and the diffusion filter based on Grooms et al. (2021) and Loose et al. (2022).

> **Compatibility baseline for review. Do not use this revision for LES production.**
> The inherited diffusion code computes a filtered work array but leaves the tendencies used by dynamics unfiltered. This affects both `gaussian` and `taper`. The first stencil and wind transfer to edges lack halo exchanges. OpenMP calls into MPI from a parallel loop. A physics-free run can skip nudging entirely. The configuration examples below document the interface only.

### What has been tested

The overlay at [65682ac](https://github.com/YYCheng-atmos/MPAS-A_spectral_nudging/commit/65682ac387d3be087e449d7a70c1f4697957c8d2) built with GNU Fortran 11.3, Open MPI 4.1.2 and SMIOL. Make builds covered both atmosphere and init_atmosphere in single precision with OpenMP. CMake also built atmosphere in double precision without OpenMP.

An eight-step dry baroclinic wave test used 162 spherical cells, 26 levels and synthetic wind targets every four seconds. This coarse mesh exercises the LES code path with `3d_smagorinsky`. It cannot establish LES accuracy. With one thread and the `mpas_dmpar` backend for multiple ranks, eight output fields matched the unpatched model exactly when nudging was off, comparing like-for-like decompositions at 1, 2 and 4 ranks.

The following checks failed with nudging enabled.

- With `config_physics_suite='none'` and all conventional schemes off, the model read targets but never called FDDA. Enabling Kessler microphysics without a PBL scheme exposed an invalid `kpbl` access in a bounds-checked run.
- With YSU, Monin–Obukhov and Kessler active, switching between no filter, Gaussian and taper changed the filter workspace but left the three wind tendency fields and eight prognostic or diagnostic fields identical. At the first nonzero forcing step, cell wind tendencies agreed across ranks. Edge tendencies differed from a single rank on all 48 partition edges with two ranks and all 125 partition edges with four ranks. Interior edges matched.
- At a 0.5 s timestep the forcing window failed to advance. Restarting three seconds into a four-second window reset the interpolation fraction to zero.

There were also failures in the unpatched model. On this small case with conventional physics off, the default `mpas_halo` backend intermittently requested invalid buffer sizes for inactive physics fields. Two ranks with two threads using `mpas_dmpar` timed out in both builds. The dry test with PBL enabled also showed rank-dependent background winds in the unpatched model. Use the isolated tendency comparisons above when diagnosing FDDA.

## 1. Installation as a minimal patch

Start from a clean copy of tag `v8.4.2` (commit `f34984b2c89353cf31c235b08d3b4acd96b37bb3`). From the patch directory, run

```bash
git clone --depth 1 --branch v8.4.2 https://github.com/MPAS-Dev/MPAS-Model.git ../MPAS-Model-8.4.2
cp -R src/. ../MPAS-Model-8.4.2/src/
cd ../MPAS-Model-8.4.2
# Use the compiler target and library environment for your installation.
make -j 4 gfortran CORE=atmosphere
```

Only the files under `src/` are part of the overlay. Retain upstream dependencies, lookup tables, licenses and build instructions. Rebuild `init_atmosphere` in a separate patched tree if preparing targets with the extra reconstructed wind fields. The patch retains the upstream v8.4.2 defaults, including four dynamics substeps.

Nudging defaults to `off`. The generated default input files are unchanged. To enable it, add a `&nudging` group and a single `fdda` input stream as described below. Omit that stream for free runs. Each target file must provide `th_fdda_new`, `qv_fdda_new`, `u_fdda_new`, and `v_fdda_new` on the model mesh and vertical levels.

## 2. Main features

**FDDA analysis nudging**

- Migrated from the MPAS-A v4.0 FDDA implementation of Bullock Jr. et al. (2018) to MPAS-A v8.2.2.
- Adds analysis nudging tendencies in `physics_tend`.
- Supports nudging for wind, temperature, and moisture fields.
- Requires preprocessed FDDA target data. The target field at the current time and the next forcing time is needed because the nudging target is linearly interpolated in time.

For standard grid/analysis nudging, use:

```fortran
config_fdda_scheme = 'analysis'
```

The previous `scaled` option should no longer be selected through `config_fdda_scheme`; in v1.1 it is handled together with the regional mask logic.

**Diffusion-based spatial filter**

- Converts the filter kernel into repeated diffusion iterations.
- Uses MPI halo exchanges, allowing filter scales much larger than the local grid spacing at relatively low communication cost.
- Supports `taper` and `gaussian` diffusion-filter shapes.
- Coefficients are computed following the GCM-Filters-style diffusion approximation.
- Use one OpenMP thread for baseline diagnostics. Multiple MPI ranks may expose partition-dependent results.

To enable scale-selective nudging with the diffusion filter:

```fortran
config_nudging_with_spatial_filter = true
config_gaussian_filter             = false  ! deprecated direct distance-convolution filter
config_diffusion_filter            = true
```

Example:

```fortran
config_filter_shape = 'taper'       ! or 'gaussian'
config_filter_scale = 1000000.0     ! m
config_n_steps      = 43
```


## 3. Diffusion type in v1.1

Anisotropic diffusion

The diffusion coefficient is scaled by `areaCell`, so the effective filtering scale varies with mesh resolution. Verify the discrete operator and its stability on the target mesh before use.

```fortran
config_fdda_diffusion_anisotropic = true
config_areacellmax = 9126471680.0   ! m^2, maximum areaCell for the 92-25 km mesh
```

Isotropic diffusion

```fortran
config_fdda_diffusion_anisotropic = false
```

The isotropic option is available, but it has not yet been tested in long-term integrations.


## 4. Nudging variables and vertical layers

Basic nudging switches follow the MPAS-A FDDA-style namelist structure, for example:

```fortran
config_fdda_t         = true
config_fdda_q         = true
config_fdda_uv        = true
config_fdda_uv_in_pbl = false
config_fdda_t_coef    = 3.0e-4
config_fdda_q_coef    = 3.0e-4
config_fdda_uv_coef   = 3.0e-4
config_fdda_int       = 21600.
```

Each variable uses an exclusive lower limit and an inclusive upper limit. A maximum of zero means no upper limit. The example selects layers 6 through 56. For example:

```fortran
config_fdda_uv_min_layer = 5
config_fdda_uv_max_layer = 56
```

Use the corresponding `t`, `q`, and `uv` layer options as needed. Detailed namelist definitions are in:

```text
src/core_atmosphere/Registry.xml
```


## 5. Regional-mask nudging

Set `config_fdda_region_mask = .true.` and choose `config_fdda_mask_type` from `scaled`, `circle`, `ellipse` or `box`. Outside the selected region, the nudging tendency is set to zero. The previous resolution-dependent `scaled` logic is also handled in this mask framework.

Resolution-scaled range

```fortran
config_fdda_scale_min = 0.0
config_fdda_scale_max = 100000.0
```

Circular mask

```fortran
config_fdda_mask_lon0   = 110.0
config_fdda_mask_lat0   = 30.0
config_fdda_mask_radius = 1500000.0
```

Elliptical mask

```fortran
config_fdda_mask_lon0      = 110.0
config_fdda_mask_lat0      = 30.0
config_fdda_mask_radius_x  = 1800000.0
config_fdda_mask_radius_y  = 900000.0
config_fdda_mask_rotation  = 30.0   ! degree, counterclockwise from local east
```

Latitude-longitude box

```fortran
config_fdda_mask_lon_min = 90.0
config_fdda_mask_lon_max = 130.0   ! if smaller than lon_min, the box crosses the dateline
config_fdda_mask_lat_min = 15.0
config_fdda_mask_lat_max = 45.0
```

## 6. Example namelist block

Historical VR92–25 km example with 56 vertical layers. Always set `config_dx_min` (metres) for the actual mesh and verify the stability bound. Use at least three diffusion steps to avoid invalid coefficient indexing. The approximation error also depends on the ratio of filter scale to mesh spacing. Do not reuse the default 92 km spacing or this step count for LES.

```fortran
&nudging
config_fdda_scheme      = 'analysis'
config_fdda_t           = true
config_fdda_q           = true
config_fdda_uv          = true
config_fdda_uv_in_pbl   = false
config_fdda_t_coef      = 3.0e-4
config_fdda_q_coef      = 3.0e-4
config_fdda_uv_coef     = 3.0e-4
config_fdda_int         = 21600. ! The nudging files are updated every 6 hours.

config_fdda_uv_min_layer = 5
config_fdda_uv_max_layer = 56

config_nudging_with_spatial_filter = true
config_gaussian_filter             = false
config_diffusion_filter            = true
config_filter_shape                = 'taper'
config_dx_min                     = 25000.0  ! illustrative only, verify on your mesh
config_filter_scale                = 1000000.0
config_n_steps                     = 43

config_fdda_diffusion_anisotropic  = true
config_areacellmax                 = 9126471680.0
/
```

The `streams.atmosphere` file should include:

```
<immutable_stream name="fdda"
                  type="input"
                  filename_template="/path/to/your/nudging/target/FDDA_VR92-25km.$Y-$M-$D_$h.$m.$s.nc"
                  filename_interval="input_interval"
                  input_interval="6:00:00" />
```

**For a 6-hour nudging interval, the target file read at 00:00:00 should contain the 06:00:00 target field. The nudging tendency is then linearly interpolated between 00:00:00 and 06:00:00. This is not an ideal design.**

## 7. Notes

- `config_gaussian_filter` refers to an older direct physical-distance convolution filter. It is retained only for testing and should normally be kept `false`.
- The Gaussian diffusion kernel is selected with `config_filter_shape='gaussian'`. The older direct-distance option has different semantics and is unsuitable for distributed grids.
- Some scripts for preparing FDDA target fields may still be workflow-dependent.
- Please check `src/core_atmosphere/Registry.xml` for the complete and latest namelist definitions and variable input requirements.


## 8. Attribution

- **Base model:** MPAS-A v8.4.2, Copyright (c) LANS and UCAR, BSD 3-Clause style license.
- **Nudging reference:** Bullock Jr. et al. (2018), MPAS-A v4.0 analysis nudging.
- **Diffusion filter references:** Grooms et al. (2021) and Loose et al. (2022).
- **This work:** Migration and extensions by Yiyuan Cheng.

Please cite the relevant original works when using this code:

- Bullock Jr., O. R., Foroutan, H., Gilliam, R. C., and Herwehe, J. A. (2018): *Adding four-dimensional data assimilation by analysis nudging to the Model for Prediction Across Scales – Atmosphere (version 4.0)*, Geosci. Model Dev., 11, 2897–2922. https://doi.org/10.5194/gmd-11-2897-2018
- Grooms, I. et al. (2021): *Diffusion-Based Smoothers for Spatial Filtering of Gridded Geophysical Data*, JAMES, 13, e2021MS002552. https://doi.org/10.1029/2021MS002552
- Loose, N. et al. (2022): *GCM-Filters: A Python Package for Diffusion-based Spatial Filtering of Gridded Data*, JOSS, 7(70), 3947. https://doi.org/10.21105/joss.03947
- MPAS-A model: https://mpas-dev.github.io
