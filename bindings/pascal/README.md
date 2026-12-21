# Free Pascal/Lazarus binding

`thebes_api.pas` loads `thebes.dll` (Windows), `libthebes.so` (Linux) or `libthebes.dylib` (macOS) at run time through DynLibs; call `LoadThebes` once before any other function and wrap return codes with `ThebesCheck` to get `EThebesError` exceptions. `LoadThebes` refuses a library whose binary interface (`thebes_abi_version`) differs from the one the unit was written for (`ThebesAbiVersion`), so a program never runs with an incompatible library.

Fill `TThebesOptions`, `TThebesIncidence` and `TThebesOrientation` with `thebes_options_default`, `thebes_incidence_default` and `thebes_orientation_default` before changing their fields: these set the `size` field, which the library checks, and which lets later versions add fields without breaking programs built for this one.

## Build and run the console test (x86_64-win64, FPC 3.2.2)

Build the DLL first (CMake option `THEBES_BUILD_CAPI=ON`), then from the repository root:

```
mkdir build\pascal
C:\lazarus\fpc\3.2.2\bin\x86_64-win64\fpc.exe -MObjFPC -O2 -FEbuild\pascal -FUbuild\pascal bindings\pascal\test_thebes.pas
copy build\thebes.dll build\pascal\
build\pascal\test_thebes.exe
```

The test reproduces SMARTIES case F2 (MATLAB printed values, tolerance 1e-11), the scattering matrix, the near field, aligned particles (which must equal the fixed incidence with the axis along x), the `E_STATE` error path and a three-wavelength gold nanorod spectrum; it prints `ALL OK` and exits with code 0 on success.

## Results

Efficiencies, albedo and cross-sections are returned in an array `q[THEBES_NQ]` indexed by `THEBES_QEXT`, `THEBES_QSCA`, `THEBES_QABS`, `THEBES_ALBEDO`, `THEBES_CEXT`, `THEBES_CSCA` and `THEBES_CABS`, and surface averages in `out[THEBES_NFIELD]` indexed by `THEBES_E2`, `THEBES_E2PERP`, `THEBES_E2PAR`, `THEBES_EABS` and `THEBES_E4`. Each row of `thebes_spectrum` holds the orientation average at `THEBES_SPEC_OA`, the fixed orientation at `THEBES_SPEC_FIXED` and the surface averages at `THEBES_SPEC_FIELD`, for example `Row[THEBES_SPEC_OA + THEBES_QEXT]`. Inputs are the wavenumber `k = 2π n_host/λ` and the relative refractive index `m = n/n_host`, as in scattnlay; `thebes_index` gives the refractive indices of the built-in materials. `thebes_spectrum_oriented` and `thebes_tmatrix_oriented` take a `TThebesOrientation` (beta, alpha, spread in radians) and a Stokes vector `(I, Q, U, V)`. Shapes take full lengths: `thebes_spheroid_new(diameter, length)` and `thebes_nanorod_new(diameter, length, cap_height)`, or the volume-equivalent radius and aspect ratios with `thebes_spheroid_new_rev(r_v, aspect)` and `thebes_nanorod_new_rev(r_v, aspect, cap_aspect)` (aspect = length/diameter, cap_aspect = cap height/radius). The fixed-orientation functions take a `PThebesIncidence` (`beta`, `alpha`, `psi` in radians; `nil` for the default): the wave travels along the lab z axis with E at `psi` from x, and the particle axis is at `beta` from the beam and azimuth `alpha` from x. `thebes_field` writes E and H at a list of lab points, six doubles per point (lab x, y, z components, re/im), with H in units of E0/Z for the host impedance Z; the T-matrix must have been computed with `get_r`.

## Notes for Lazarus applications

- The DLL is built with MSVC and OpenMP; it needs the Visual C++ 2015-2022 runtime (`vcruntime140.dll`, `msvcp140.dll`, `vcomp140.dll`) unless built with `THEBES_STATIC_CRT=ON` (OpenMP still needs `vcomp140.dll`).
- Mask FPU exceptions (`SetExceptionMask`) before calling the library, as for any C/C++ numerical code.
- Long calls (spectra) block the calling thread; run them from a `TThread` in a GUI. `thebes_set_num_threads` applies to calls from every thread. The log callback is called from the thread that runs the calculation or its worker threads (one call at a time), so it must not touch the GUI directly: use `TThread.Queue` or `Synchronize`.
- Complex arrays are interleaved `re, im` doubles; matrices from `thebes_tmatrix_block` are column-major.
