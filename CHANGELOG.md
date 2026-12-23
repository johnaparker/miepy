## 1.2.0 - 2026-12-22
### Upgrading from 1.1
**Install separately, if you use them:**
- VPython, for `miepy.visualize`: `pip install "miepy[visual]"`
- numpy-quaternion, for `import quaternion` or anything `miepy.quaternion` does not cover
- pandas, sympy and tqdm

**Results that change** (1.1 was wrong; rerun anything that relied on these):
- Sources: `dft_beam` at more than one wavelength, `point_dipole` angular far-fields, and plane waves with negative `theta`
- Particles: off-center `sphere_cluster_particle`, magnetic spheres, `cylinder` with a custom `Nint`, and particles that differ only in `tmatrix_lmax`
- Lattices at oblique incidence, and an `interface` that is away from `z=0` or lit from above
- `cluster.E_angular`, `H_angular` and `microscope`, whose values are also about 1e6 times smaller because of a larger default radius
- Multipole cross-sections with a particle within a few nm of the origin, and fields very close to the center of a sphere
- `cluster.E_field` and `H_field` inside of spheres, which were 0
- The sign of the field of `plane_wave.from_string` for x-polarized waves along -y and -z, and y-polarized waves along -x. This matters when adding such a wave to another source; cross-sections and forces of a single wave are the same

**New errors**, where 1.1 gave a wrong answer: `standing=True`, magnetic non-spherical particles, a list of materials of the wrong length, and positions outside of a 2D `grid_interpolate_source`. The axes of that 2D grid must now also be in ascending order

**New warnings:**
- The default solver did not converge, so the slower exact solver was used
- `cluster` fields within the circumscribing sphere of a non-spherical or core-shell particle are now NaN instead of 0; pass `mask=True` to get 0

### Changes
- Python 3.14 and 3.15 wheels
- Far fewer dependencies: only numpy, scipy, matplotlib and pyyaml are required, with lower minimum versions. pandas, sympy, tqdm, numpy-quaternion and spherical (and through them numba and spinsfast) are no longer installed
- VPython is now optional: `miepy.visualize` requires `pip install "miepy[visual]"`
- `miepy.quaternion` is now a built-in module with part of the numpy-quaternion API: constructors, conversions, arithmetic and rotating vectors. For the rest (powers, exponentials, `slerp`, ...), or to `import quaternion`, install numpy-quaternion yourself; its quaternions are still accepted by MiePy
- Bug fix: `sphere_cluster_particle` gave wrong results when the particle was not centered on the origin (since 1.1.0)
- Bug fix: periodic lattices in `sphere_cluster` used the wrong sign for the phase between unit cells. Results change whenever the source has a wavevector component along the lattice, e.g. at oblique incidence
- Bug fix: plane waves reflected or transmitted by an `interface` that is not at `z=0` had the wrong phase
- Bug fix: plane waves arriving at an `interface` from above (`theta` > pi/2) had a reflection coefficient above 1, and the phase was wrong for total internal reflection
- Bug fix: wrong results for magnetic materials. `sphere_cluster` and `single_mie_sphere` used the wrong index of refraction for a sphere with a permeability other than 1, and `cluster` ignored the permeability of the particles and the medium. `cluster` now raises a `NotImplementedError` for magnetic materials with particles that are not made of spheres
- Bug fix: `cluster.E_angular`, `cluster.H_angular` and `cluster.microscope` were evaluated at a distance of one wavelength instead of in the far-field. The default radius is now 1e6 wavelengths as in `sphere_cluster`, so field values are about 1e6 times smaller; multiply by the radius to compare amplitudes
- `cluster.E_field` and `cluster.H_field` now return the exact fields inside of spheres instead of 0. For non-spherical and core-shell particles, the fields within the circumscribing sphere are not available, since the expansion of the fields is not guaranteed to be valid there: they are now NaN instead of 0, with a `RuntimeWarning`. Use `mask=True` to set them to 0
- Bug fix: a `plane_wave` with `theta` outside of [0, pi] was expanded with the wrong polarization, so clusters were solved for a different wave than the one returned by `E_field`
- Bug fix: `plane_wave.from_string` returned a field with the opposite sign for x-polarized waves along -y and -z, and y-polarized waves along -x
- Bug fix: `standing=True` was silently ignored by all sources; it now raises a `NotImplementedError`. Add two counter-propagating sources together instead
- Bug fix: fields were NaN at the exact center of a sphere, and everywhere inside of a perfectly conducting sphere
- Bug fix: `vsh_source.H_field` was missing a factor of -i, and `vsh_source.E_angular` and `H_angular` returned wrong far-fields
- Bug fix: errors raised by `sphere_cluster.H_field` with an interface, and by `plane_wave.E_angular` and `H_angular` for array-valued angles. The latter now return both angular components, as for other sources
- Bug fix: `E_field_from_particle` and `H_field_from_particle` with `source=False` corrupted the solved incident coefficients
- Bug fix: `dft_beam` reused the angular spectrum of the first wavelength it was evaluated at
- Bug fix: `point_dipole.E_angular` and `H_angular` returned wrong far-fields
- Bug fix: `cluster.update` did not update the positions of the particle objects
- Bug fix: setting a particle's `position` overwrote the array it was created with
- Bug fix: `cylinder` ignored its `Nint` argument
- Bug fix: particles in a `cluster` that differed only in `tmatrix_lmax` shared one T-matrix
- Bug fix: `sphere_cluster` accepted a list of materials whose length did not match the number of spheres; it now raises a `ValueError`
- Bug fix: errors raised by plane wave fields with `spherical=True`, array-valued `origin`, `cluster_coefficients` with a reduced `lmax`, `sphere_cluster.E_angular(source=True)`, `y_translation_1d`, `z_translation_1d`, `drude_lorentz`, `material_info_by_author`, `plot_material_by_author`, `integral_project_source`, the interior of conducting spheres in `single_mie_sphere`, and printing `core_shell` and `dft_beam` objects
- Bug fix: spherical Bessel functions were inaccurate for small arguments, giving wrong multipole cross-sections for particles within a few nm of the origin (including one that `origin='auto'` centers on), and wrong fields near the center of a particle
- Bug fix: the default BiCGSTAB solver could return an unconverged solution without any warning. The exact solver is now used if it does not converge, and a `RuntimeWarning` is issued
- Bug fix: `grid_interpolate_source` read out-of-bounds memory at and just past the edge of a 2D grid. Positions outside of the grid now raise an error, as for 3D grids, and non-uniform grids are supported
- Bug fix: solving the interactions of a small system could crash Python on Windows machines with many cores
- Bug fix: `extended_precision=True` raised an error on Linux, since the build never detected libquadmath
- Bug fix: invalid arguments to functions in `miepy.cpp` raise a `ValueError` instead of crashing Python

## 1.1.0 - 2026-03-18
- New C++ T-matrix solver for non-spherical particles and `sphere_cluster_particle`. It replaces the Fortran NFM-DS code, so building MiePy no longer needs a Fortran compiler
- Optional GPU backend using JAX: `pip install miepy[gpu]`, then `miepy.backends.set_backend('gpu')`
- `cluster` and `sphere_cluster` accept a `method` argument to choose the solver: `miepy.solver.bicgstab` (default) or `miepy.solver.exact`
- `extended_precision` option for spheroids, ellipsoids, regular prisms and cubes, and a warning when a T-matrix calculation is ill-conditioned
- Faster interactions, forces, torques and plane wave expansions
- Bug fix: `core_shell` particles in a `cluster` had T-matrices with the wrong phase, which could give negative absorption (since 0.6.0)

## 1.0.2 - 2025-10-14
- New `miepy` command to run the examples, e.g. `uvx miepy fields`. The examples are now installed with the package

## 1.0.1 - 2025-10-13
- Release workflow fixes only; no changes to the package

## 1.0.0 - 2025-10-13
- Wheels for Windows and Intel macOS. The macOS wheels now require macOS 15
- No changes to the API or to results

## 0.6.0 - 2025-10-12
- Python 3.11 or newer is required, with wheels for Python 3.11 to 3.13 on Linux and Apple silicon macOS
- Works with current versions of NumPy; `spherical` replaces `spherical_functions` as a dependency
- New `vsh_source` for a single vector spherical harmonic mode
- `E_field` and `H_field` functions for `single_mie_core_shell`
- New predefined material: Cr
- Bug fix: wrong Mie coefficients for core-shell particles
- Bug fix: `miepy.core_shell` was not importable from the top-level package
- Bug fix: all `sphere_cluster_particle` objects in a `cluster` shared the T-matrix of the first one
- Bug fix: the x and y components of a `point_dipole` were too weak by a factor of sqrt(2) relative to z

## 0.5 - 2020-05-11
- New types of particles: `sphere_cluster_particle` for reducing a collection of spheres to a single particle. `miepy.core_shell` for a core-shell particle.
- New `dft_beam` and `scalar_dft_beam` sources that take as input the E field in an XY-plane, and the angular far-field is determined via a discrete Fourier transform
- New SLM-type source `miepy.sources.phase_only_slm` to phase modulate a beam
- `cluster.microscope` feature to compute simulated microscope images of clusters
- New optional optimization: `miepy.sources.grid_interpolate_source` takes a source and precomputes the structure coefficients on a grid for later interpolation
- Better performance for `miepy.cluster` that contains many `miepy.sphere` particles
- Other small performance enhancements
- Bug fix: forces and torques off by an index of refraction of the medium

## 0.4.4 - 2020-04-26
- Bug fix: forces and torques off by an index of refraction of the medium, including `single_mie_sphere.radiation_force`
- Gaussian and Hermite-Gaussian beams use the angular profile from 0.4.2 again, undoing the change in 0.4.3

## 0.4.3 - 2020-03-20
- First versions of `dft_beam`, `core_shell` and `cluster.microscope`, described under 0.5
- `force` and `torque` of a cluster now return arrays of shape `[N, 3]` instead of `[3, N]`
- `E_angular` and `H_angular` of sources accept an `origin`
- `miepy.dielectric` to create a material from its index of refraction or permittivity
- Different angular profile for tightly focused Gaussian and Hermite-Gaussian beams
- VPython is now a dependency
- Bug fix: beams were not expanded again when `lmax` changed
- Bug fix: tightly focused beams could fail to converge
- Bug fix: `reduced_index` returned the index of the mode with the opposite m

## 0.4.2 - 2019-05-09
- `source` and `wavelength` are now required arguments of `cluster` and `sphere_cluster`
- Functions for loading and creating materials moved from `miepy.materials` to `miepy.material_functions`
- Removed the `interface` argument from the field functions of `sphere_cluster`
- Combined sources can be reflected and transmitted by an interface
- `point_dipole` supports far-fields and spherical coordinates

## 0.4 - 2019-05-02
- Support for including an interface (substrate) in the simulation; all sources can be transmitted and reflected
- Non-axisymmetric particles are now supported; ellipsoids, cubes, and regular prisms are defined
- Focal fields of focused beams are computed exactly using the angular spectrum rather than via paraxial limit expressions
- 3D scene visualization using the VPython library
- Microscope module for producing simulated images of clusters through a lens system
- New metal material for perfectly conducting objects
- Method to compute the local density of states (LDOS)
- Faster T-matrix initialization for particles of the same geometry by caching the non-rotated T-matrix
- Performance critical code re-written in C++ and binded using pybind11; large speed-up for smaller clusters
- Experimental support for OpenMP for shared-memory parallel execution
- Platform support: now builds on Linux, MacOS and Windows

## 0.4.0 - 2018-09-26
- First release on PyPI, with wheels for Linux and macOS. An early version of 0.4 (released as 0.4.1), with the C++ code, OpenMP support and T-matrix caching
- Periodic lattices in one and two dimensions

## 0.3 - 2018-07-16
- Extension to non-spherical particles (spheroids and cylinders) using the T-matrix method
- Plane waves and beams now have theta and phi variables to control their incident direction
- 30x performance improvement for larger clusters

## 0.2 - 2018-06-13
- New cluster class and removal of old spheres class for easier cluster creation
- More useful E and H field functions that include interior field expansion, an option to mask the interior fields, a far-field option for more efficient far-field expansion, and a spherical option for evaluation the fields in spherical coordinates
- Paraxial and non-paraxial focused beams have been added using a new source decomposition method (a hybrid near-field point-matching and far-field integration method)
- All beams can now be power and phase controlled
- New beams: bigaussian and paraxial (a generic paraxial beam with an arbitrary scalar potential)
- VSH expansion coefficients combined into single array instead of two throughout the API
- New example: focused Gaussian beam
- Removed old cross-sections module

## 0.1 - 2018-03-29
