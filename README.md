# MPAS-A spectral nudging for MPAS v8.4.2

This research branch extends [Yiyuan Cheng's original patch](https://github.com/YYCheng-atmos/MPAS-A_spectral_nudging/commit/ab291d4199a2b2f2d5debc3de131fc768009a44e) with distributed diffusion filtering, corrected wind projection and a horizontal-mean option for LES. The [initial port](https://github.com/YYCheng-atmos/MPAS-A_spectral_nudging/commit/65682ac387d3be087e449d7a70c1f4697957c8d2) retains the earlier behavior, including a missing write-back of filtered tendencies.

## Install

Start with a **clean** [v8.4.2 tree](https://github.com/MPAS-Dev/MPAS-Model/tree/f34984b2c89353cf31c235b08d3b4acd96b37bb3). Older overlays replaced `mpas_atmphys_driver.F`. This version requires the upstream driver.

```bash
git clone --depth 1 --branch v8.4.2 https://github.com/MPAS-Dev/MPAS-Model.git ../MPAS-Model-8.4.2
cp -R src/. ../MPAS-Model-8.4.2/src/
cd ../MPAS-Model-8.4.2
make -j 4 gfortran CORE=atmosphere OPENMP=true
```

Use the upstream dependencies, libraries and runtime tables for your compiler. Build with physics support even for `config_physics_suite='none'`. Build `init_atmosphere` separately with this overlay for reconstructed wind output. Use one local block per MPI rank. FDDA defaults to off. Omit the input stream for free runs.

## Choose the horizontal constraint

FDDA interpolates each target in time, subtracts the instantaneous model field and multiplies by the relaxation rate in s⁻¹. It applies the horizontal operation to this tendency, then applies layer limits, height and regional weights once. Final wind tendencies are exchanged and projected to edge normals.

| Use case | Horizontal operation |
| --- | --- |
| Flat, homogeneous periodic LES with reference profiles | Area-weighted mean error at each model level. A uniform tendency leaves horizontal fluctuations directly unforced. Changes in mean shear can still affect turbulence. |
| Spatially varying flow or a refinement within a global mesh | Gaussian low-pass filter of the error. Choose scales supported by the reference data. |
| Pointwise analysis nudging for comparison | Leave both `config_fdda_horizontal_mean` and `config_nudging_with_spatial_filter` false. |

The mean covers the **whole domain before masking**. A regional mask cannot turn it into a regional mean. Over terrain, a model level can span different heights.

### Wind-only periodic example

Add this group to `namelist.atmosphere`. The three-hour relaxation time is independent of the six-hour input cadence. Temperature and moisture nudging otherwise default to true when analysis nudging is enabled.

```fortran
&nudging
 config_fdda_scheme = 'analysis'
 config_fdda_int = 21600.
 config_fdda_uv = .true.
 config_fdda_uv_coef = 9.25925926e-5
 config_fdda_t = .false.
 config_fdda_q = .false.
 config_fdda_horizontal_mean = .true.
 config_nudging_with_spatial_filter = .false.
 config_diffusion_filter = .false.
 config_fdda_uv_z_start = 0.
 config_fdda_uv_z_full = 0.
/
```

### Switch to scale-selective wind forcing

Replace the corresponding settings in the same group. The 1 km length and degree 43 were tested on a periodic 100 m mesh. Choose both for your mesh and target.

```fortran
 config_fdda_horizontal_mean = .false.
 config_nudging_with_spatial_filter = .true.
 config_gaussian_filter = .false.
 config_diffusion_filter = .true.
 config_filter_shape = 'gaussian'
 config_filter_scale = 1000.
 config_dx_min = 0.
 config_n_steps = 43
 config_fdda_diffusion_anisotropic = .false.
 config_fdda_uv_z_start = 200.
 config_fdda_uv_z_full = 500.
```

The direct-distance convolution has been removed. Enabling `config_gaussian_filter` stops the run with a migration message. `sigma_gaussianfilter` is accepted but unused. Mean and diffusion modes are mutually exclusive.

## Supply time-dependent targets

Add the immutable stream inside `<streams>` in `streams.atmosphere`. Set a fixed reference time aligned with the files, including on restart.

```xml
<immutable_stream name="fdda" type="input"
    filename_template="FDDA.$Y-$M-$D_$h.$m.$s.nc"
    reference_time="2010-10-23_00:00:00"
    filename_interval="input_interval"
    input_interval="06:00:00" />
```

- Preserve the existing look-ahead convention. A record stamped **00 UTC contains the 06 UTC target**. The 06 UTC record contains the 12 UTC target.
- Supply `u_fdda_new` and `v_fdda_new` (east and north on a sphere, X and Y on a plane, m/s), `th_fdda_new` (dry potential temperature, K) and `qv_fdda_new` (water vapor mixing ratio, kg/kg). NetCDF dimensions are `(Time, nCells, nVertLevels)` on the model mesh. Validate units, coordinates and custom missing-data codes before running.
- Align cold start with a forcing time. The initial model state supplies the first left endpoint. Match `config_fdda_int` in seconds to the stream interval and use a shorter model step. Fractional steps and window crossings between steps are supported.
- Restart with the **same active variables and schedule**. The restart file provides `*_fdda_old` and the stream reloads the right endpoint. Missing enabled arrays, nonfinite values and extreme fill values (absolute value ≥ 10³⁰) stop the run. Use a cold start when migrating from older code.

## Height and regional control

Use the same options independently for `uv`, `t` and `q`.

- `config_fdda_uv_z_start` and `config_fdda_uv_z_full` use layer-center metres above ground. A half-cosine raises the weight from zero to one between these heights. Equal positive values give a step. Both zero apply full weight at every allowed height.
- `config_fdda_uv_min_layer=5` and `config_fdda_uv_max_layer=56` select levels 6 through 56. An upper bound of zero removes that limit.
- **LES ignores `*_in_pbl`**, warning on a requested exclusion. Use explicit heights to protect the surface layer. Legacy exclusion remains available for non-LES MYNN and YSU runs.
- Enable `config_fdda_region_mask` and set `config_fdda_mask_type` to `circle`, `ellipse`, `box` or `scaled`. Geographic masks require a sphere. See [Registry.xml](src/core_atmosphere/Registry.xml) for locations, extents, rotation and transition widths. A scaled mask uses mean incident `dcEdge` and `config_fdda_scale_min/max` in metres. The legacy `config_fdda_scheme='scaled'` is supported.
- A zero cell weight prevents local cell forcing. Both sides of a mask can contribute to the low-pass estimate. A shared edge averages the two final cell tendencies.

## Interpreting the diffusion scale

For the [Gaussian kernel](https://gcm-filters.readthedocs.io/en/latest/theory.html) on a uniform plane the amplitude response is `exp(−k²L²/24)`, where `L=config_filter_scale` in metres and `k` is angular wavenumber. The Gaussian standard deviation is `L/√12`. Half amplitude occurs near wavelength `1.54 L`. The alternative `'taper'` uses a cubic transition for `2 < kL < 2π`.

The flux operator uses shared edge conductances, skips missing exterior neighbors and conserves the area integral before masking up to roundoff. The legacy `config_fdda_diffusion_anisotropic=.true.` selects variable diffusivity scaled by the mean area of each edge's two cells. Set `config_areacellmax=0.` to normalize by the global maximum. This changes the local effective filter length.

Set `config_dx_min=0.` to derive a conservative spectral bound from the operator. A positive value can widen that bound. Specify `config_n_steps` of at least 3. Inspect the logged sampled gain and maximum absolute response error. The code corrects sampled negative gain before DC normalization, warns above 0.01 error and stops above 0.05. Rounding can leave tiny negative values. These checks do not establish a physically suitable cutoff. Each order costs one halo exchange per filtered component.

## Validation and diagnostics

The CPU tests used GNU Fortran 11.3, Open MPI 4.1.2 and SMIOL with single-precision Make/OpenMP debug and double-precision CMake builds. In short spherical runs, Gaussian FDDA matched across 1, 2 and 4 ranks, including partition edges. Split restarts matched continuous integrations. The overlay also fixes two upstream OpenMP behaviors affecting free runs, namely writes across thread slices and nested worksharing in the legacy halo backend.

A 24 × 24 × 40 periodic case used 100 m horizontal spacing and 40 steps of 0.2 s with 3-D Smagorinsky dynamics. The two imposed long-wave tendency amplitudes were about 75% and 69% of pointwise nudging. Both short-wave responses were below 10⁻⁶. Peak edge tendency differences across decompositions were about 1.12 × 10⁻⁸ m/s². GPU offload, PIO and long production LES runs remain unverified.

For a new case, output `rufddaten`, `rvfddaten`, `rufddaten_Edge`, `rthfddaten`, `rqvfddaten` and prognostic winds. Compare against a free integration and repeat with a second decomposition. The `filtered` array holds only the last filtered component before masks. Check spectra, fluxes and budgets before interpreting a change in the mean wind.

## Attribution

- **Base model:** MPAS-A v8.4.2, Copyright (c) LANS and UCAR, BSD 3-Clause style license.
- **Nudging reference:** Bullock Jr. et al. (2018), MPAS-A v4.0 analysis nudging.
- **Diffusion filter references:** Grooms et al. (2021) and Loose et al. (2022).
- **This work:** Migration and extensions by Yiyuan Cheng.

Please cite the relevant original works when using this code:

- Bullock Jr., O. R., Foroutan, H., Gilliam, R. C., and Herwehe, J. A. (2018): *Adding four-dimensional data assimilation by analysis nudging to the Model for Prediction Across Scales – Atmosphere (version 4.0)*, Geosci. Model Dev., 11, 2897–2922. https://doi.org/10.5194/gmd-11-2897-2018
- Grooms, I. et al. (2021): *Diffusion-Based Smoothers for Spatial Filtering of Gridded Geophysical Data*, JAMES, 13, e2021MS002552. https://doi.org/10.1029/2021MS002552
- Loose, N. et al. (2022): *GCM-Filters: A Python Package for Diffusion-based Spatial Filtering of Gridded Data*, JOSS, 7(70), 3947. https://doi.org/10.21105/joss.03947
- MPAS-A model: https://mpas-dev.github.io
