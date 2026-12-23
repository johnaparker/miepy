"""The Generalized Mie Theory (GMT) for a collection of particles."""

import warnings
from functools import partial

import numpy as np

import miepy
from miepy.sphere_cluster import _build_n_index


# TODO: make several properties... such as wavelength, source, position, etc.
# TODO: prefer manual solve calls ratehr than auto solve calls (or have an auto_solve option)
# TODO: swap position indices, so that [N,3] => [3,N]
class cluster:
    """Solve Generalized Mie Theory for an N particle cluster in an arbitray source profile."""

    def __init__(
        self,
        *,
        particles,
        source,
        wavelength,
        lmax,
        medium=None,
        origin=None,
        symmetry=None,
        interface=None,
        interactions=True,
        method=None,
    ):
        """Arguments:
        particles[N]  list of particle objects
        source        source object specifying the incident E and H functions
        wavelength    wavelength to solve the system at
        lmax          maximum number of orders to use in angular momentum expansion (int)
        medium        (optional) material medium (must be non-absorbing; default=vacuum)
        origin        (optional) system origin around which to compute cluster quantities (default = [0,0,0]). Choose 'auto' to automatically choose origin as center of geometry.
        symmetry      (optional) specify system symmetries (default: no symmetries)
        interface     (optional) include an infinite interface (default: no interface)
        interactions  (optional) If True, include particle interactions (bool, default=True).
        method        (optional) solver method: miepy.solver.bicgstab or miepy.solver.exact (default: bicgstab, which falls back to exact if it does not converge)
        """
        self.interface = interface
        if interface is not None:
            raise NotImplementedError("interface with miepy.cluster not yet supported")

        if symmetry is not None:
            raise NotImplementedError("symmetries with miepy.cluster not yet supported")

        ### system properties
        self.source = source
        self.wavelength = wavelength
        self.lmax = lmax
        self.rmax = miepy.vsh.lmax_to_rmax(lmax)
        self.interactions = interactions
        self.method = method

        ### set the medium
        if medium is None:
            self.medium = miepy.materials.vacuum()
        else:
            self.medium = medium
            if (self.medium.eps(self.wavelength).imag != 0) or (self.medium.mu(self.wavelength).imag != 0):
                raise ValueError("medium must be non-absorbing")

        ### particle properties
        self.particles = particles if isinstance(particles, list) else [particles]
        self.Nparticles = len(self.particles)
        self.position = np.empty([self.Nparticles, 3], dtype=float)
        self.material = np.empty([self.Nparticles], dtype=object)
        self.tmatrix = np.empty([self.Nparticles, 2, self.rmax, 2, self.rmax], dtype=complex)

        ### calculate T-matrices
        tmatrices = {}
        for i in range(self.Nparticles):
            self.position[i] = self.particles[i].position
            self.material[i] = self.particles[i].material

            key = self.particles[i]._dict_key(wavelength)
            if key in tmatrices:
                self.particles[i].tmatrix_fixed = tmatrices[key]
                self.particles[i]._rotate_fixed_tmatrix()
                self.tmatrix[i] = self.particles[i].tmatrix
            else:
                self.tmatrix[i] = self.particles[i].compute_tmatrix(
                    lmax, wavelength, self.medium.eps(wavelength), mu_m=self.medium.mu(wavelength)
                )
                tmatrices[key] = self.particles[i].tmatrix_fixed

        ### set the origin
        self.auto_origin = False
        if origin is None:
            self.origin = np.zeros(3)
        elif isinstance(origin, str) and origin == "auto":
            self.auto_origin = True
            self.origin = np.average(self.position, axis=0)
        else:
            self.origin = np.asarray(origin)

        ### build material data of particles
        self.material_data = miepy.material_functions.material_struct(
            self.material, self.medium, wavelength=self.wavelength
        )

        ### interior mie coefficients (only known for spheres)
        self.mie_int = np.full([self.Nparticles, 2, self.lmax], np.nan, dtype=complex)
        mie_int = {}
        for i, particle in enumerate(self.particles):
            if isinstance(particle, miepy.sphere):
                key = particle._dict_key(wavelength)
                if key not in mie_int:
                    mie_int[key] = self._interior_mie_coefficients(i)
                self.mie_int[i] = mie_int[key]

        ### expansion coefficients (p_int is NaN if the particle is not a sphere)
        self.p_inc = np.zeros([self.Nparticles, 2, self.rmax], dtype=complex)
        self.p_scat = np.zeros([self.Nparticles, 2, self.rmax], dtype=complex)
        self.p_int = np.zeros([self.Nparticles, 2, self.rmax], dtype=complex)
        self.p_src = np.zeros([self.Nparticles, 2, self.rmax], dtype=complex)

        ### cluster expansion coefficients
        self.p_cluster = None

        ### solve the interactions
        self.solve()

    def __repr__(self):
        return f"""{self.__class__.__name__}:
    Nparticles = {self.Nparticles}
    source = {self.source}
    wavelength = {self.wavelength:.2e}
    medium = {self.medium}
    lmax = {self.lmax}
    origin = {self.origin}
    """

    # TODO: interface more like E_field
    def E_field_from_particle(self, i, x, y, z, source=True):
        """Compute the electric field around particle i.

        Arguments:
            i        particle number
            x        x position (array-like)
            y        y position (array-like)
            z        z position (array-like)
            source   Include the source field (bool, default=True)

        Returns: E[3,...]
        """
        rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])

        E_sph = miepy.expand_E(self.p_scat[i], self.material_data.k_b, mode=miepy.vsh_mode.outgoing)(rad, theta, phi)
        Escat = miepy.coordinates.vec_sph_to_cart(E_sph, theta, phi)

        p = self.p_inc[i]
        if not source:
            p = p - self.p_src[i]
        E_sph = miepy.expand_E(p, self.material_data.k_b, mode=miepy.vsh_mode.incident)(rad, theta, phi)
        Einc = miepy.coordinates.vec_sph_to_cart(E_sph, theta, phi)

        return Escat + Einc

    def H_field_from_particle(self, i, x, y, z, source=True):
        """Compute the magnetic field around particle i.

        Arguments:
            i        particle number
            x        x position (array-like)
            y        y position (array-like)
            z        z position (array-like)
            source   Include the source field (bool, default=True)

        Returns: H[3,...]
        """
        rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])

        H_sph = miepy.expand_H(
            self.p_scat[i],
            self.material_data.k_b,
            mode=miepy.vsh_mode.outgoing,
            eps=self.material_data.eps_b,
            mu=self.material_data.mu_b,
        )(rad, theta, phi)
        Hscat = miepy.coordinates.vec_sph_to_cart(H_sph, theta, phi)

        p = self.p_inc[i]
        if not source:
            p = p - self.p_src[i]

        H_sph = miepy.expand_H(
            p,
            self.material_data.k_b,
            mode=miepy.vsh_mode.incident,
            eps=self.material_data.eps_b,
            mu=self.material_data.mu_b,
        )(rad, theta, phi)
        Hinc = miepy.coordinates.vec_sph_to_cart(H_sph, theta, phi)

        return Hscat + Hinc

    def E_source(self, x1, x2, x3, far=False, spherical=False):
        """Compute the electric field from the source.

        Arguments:
            x1        x/r position (array-like)
            x2        y/theta position (array-like)
            x3        z/phi position (array-like)
            far       (optional) use expressions valid only for far-field (bool, default=False)
            spherical (optional) input/output in spherical coordinates (bool, default=False)

        Returns: E[3,...]
        """
        E = self.source.E_field(x1, x2, x3, self.material_data.k_b, far=far, spherical=spherical)
        return E

    def H_source(self, x1, x2, x3, far=False, spherical=False):
        """Compute the magnetic field from the source.

        Arguments:
            x1        x/r position (array-like)
            x2        y/theta position (array-like)
            x3        z/phi position (array-like)
            far       (optional) use expressions valid only for far-field (bool, default=False)
            spherical (optional) input/output in spherical coordinates (bool, default=False)

        Returns: H[3,...]
        """
        factor = (self.material_data.eps_b / self.material_data.mu_b) ** 0.5
        H = self.source.H_field(x1, x2, x3, self.material_data.k_b, far=far, spherical=spherical)
        return factor * H

    def E_field(self, x1, x2, x3, interior=True, source=True, mask=False, far=False, spherical=False):
        """Compute the electric field due to all particles.

        Arguments:
            x1        x/r position (array-like)
            x2        y/theta position (array-like)
            x3        z/phi position (array-like)
            interior  (optional) compute interior fields (bool, default=True). Only available for spheres: for any
                      other particle, the fields within its circumscribing sphere are NaN. If False, use the
                      expansion of the scattered fields everywhere, which can diverge within that sphere
            source    (optional) include the source field (bool, default=True)
            mask      (optional) set interior fields to 0 (bool, default=False)
            far       (optional) use expressions valid only for far-field (bool, default=False)
            spherical (optional) input/output in spherical coordinates (bool, default=False)

        Returns: E[3,...]
        """
        x1, x2, x3 = (np.asarray(x) for x in (x1, x2, x3))
        shape = max(*[x.shape for x in (x1, x2, x3)], key=len)
        E = np.zeros((3,) + shape, dtype=complex)

        if spherical:
            (x, y, z) = miepy.coordinates.sph_to_cart(x1, x2, x3, origin=self.origin)
        else:
            (x, y, z) = (x1, x2, x3)

        if far:
            expand = miepy.expand_E_far
        else:
            expand = partial(miepy.expand_E, mode=miepy.vsh_mode.outgoing)

        for i in range(self.Nparticles):
            rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])
            with np.errstate(divide="ignore", invalid="ignore"):  # singular at the center of the particle
                E_sph = expand(self.p_scat[i], self.material_data.k_b)(rad, theta, phi)
            E += miepy.coordinates.vec_sph_to_cart(E_sph, theta, phi)

        if source:
            E += self.E_source(x, y, z, far=far, spherical=False)

        # TODO: what if x is scalar...
        if interior and not mask and not far:
            for i in range(self.Nparticles):
                x0, y0, z0 = self.position[i]
                idx = (x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2 < self.particles[i].enclosed_radius() ** 2
                if not isinstance(self.particles[i], miepy.sphere):
                    self._fill_unknown_fields(E, idx, self.particles[i])
                    continue
                if self.particles[i].conducting:
                    E[:, idx] = 0  # fields vanish inside a perfect conductor
                    continue

                k_int = 2 * np.pi * self.material_data.n[i] / self.wavelength

                rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])
                E_sph = miepy.expand_E(self.p_int[i], k_int, mode=miepy.vsh_mode.interior)(
                    rad[idx], theta[idx], phi[idx]
                )
                E[:, idx] = miepy.coordinates.vec_sph_to_cart(E_sph, theta[idx], phi[idx])

        if mask and not far:
            for i in range(self.Nparticles):
                x0, y0, z0 = self.position[i]
                idx = (x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2 < self.particles[i].enclosed_radius() ** 2
                E[:, idx] = 0

        # TODO: does this depend on the origin?
        if spherical:
            E = miepy.coordinates.vec_cart_to_sph(E, theta=x2, phi=x3)

        return E

    def H_field(self, x1, x2, x3, interior=True, source=True, mask=False, far=False, spherical=False):
        """Compute the magnetic field due to all particles.

        Arguments:
            x1        x/r position (array-like)
            x2        y/theta position (array-like)
            x3        z/phi position (array-like)
            interior  (optional) compute interior fields (bool, default=True). Only available for spheres: for any
                      other particle, the fields within its circumscribing sphere are NaN. If False, use the
                      expansion of the scattered fields everywhere, which can diverge within that sphere
            source    (optional) include the source field (bool, default=True)
            mask      (optional) set interior fields to 0 (bool, default=False)
            far       (optional) use expressions valid only for far-field (bool, default=False)
            spherical (optional) input/output in spherical coordinates (bool, default=False)

        Returns: H[3,...]
        """
        x1, x2, x3 = (np.asarray(x) for x in (x1, x2, x3))
        shape = max(*[x.shape for x in (x1, x2, x3)], key=len)
        H = np.zeros((3,) + shape, dtype=complex)

        if spherical:
            (x, y, z) = miepy.coordinates.sph_to_cart(x1, x2, x3, origin=self.origin)
        else:
            (x, y, z) = (x1, x2, x3)

        if far:
            expand = miepy.expand_H_far
        else:
            expand = partial(miepy.expand_H, mode=miepy.vsh_mode.outgoing)

        for i in range(self.Nparticles):
            rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])
            with np.errstate(divide="ignore", invalid="ignore"):  # singular at the center of the particle
                H_sph = expand(
                    self.p_scat[i], self.material_data.k_b, eps=self.material_data.eps_b, mu=self.material_data.mu_b
                )(rad, theta, phi)
            H += miepy.coordinates.vec_sph_to_cart(H_sph, theta, phi)

        if source:
            H += self.H_source(x, y, z, far=far, spherical=False)

        # TODO: what if x is scalar...
        if interior and not mask and not far:
            for i in range(self.Nparticles):
                x0, y0, z0 = self.position[i]
                idx = (x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2 < self.particles[i].enclosed_radius() ** 2
                if not isinstance(self.particles[i], miepy.sphere):
                    self._fill_unknown_fields(H, idx, self.particles[i])
                    continue
                if self.particles[i].conducting:
                    H[:, idx] = 0  # fields vanish inside a perfect conductor
                    continue

                k_int = 2 * np.pi * self.material_data.n[i] / self.wavelength

                rad, theta, phi = miepy.coordinates.cart_to_sph(x, y, z, origin=self.position[i])
                H_sph = miepy.expand_H(
                    self.p_int[i],
                    k_int,
                    eps=self.material_data.eps[i],
                    mu=self.material_data.mu[i],
                    mode=miepy.vsh_mode.interior,
                )(rad[idx], theta[idx], phi[idx])
                H[:, idx] = miepy.coordinates.vec_sph_to_cart(H_sph, theta[idx], phi[idx])

        if mask and not far:
            for i in range(self.Nparticles):
                x0, y0, z0 = self.position[i]
                idx = (x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2 < self.particles[i].enclosed_radius() ** 2
                H[:, idx] = 0

        # TODO: does this depend on the origin?
        if spherical:
            H = miepy.coordinates.vec_cart_to_sph(H, theta=x2, phi=x3)

        return H

    def E_angular(self, theta, phi, radius=None, source=False):
        """Compute the electric field due to all particles in the far-field in spherical coordinates.

        Arguments:
            theta    theta position (array-like)
            phi      phi position (array-like)
            radius   r position (default: large value)
            source   (bool) include the angular source fields (default: False)
        """
        # TODO better expression far default far-radius
        if radius is None:
            radius = 1e6 * 2 * np.pi / self.material_data.k_b

        return self.E_field(radius, theta, phi, interior=False, source=source, far=True, spherical=True)[1:]

    def H_angular(self, theta, phi, radius=None, source=False):
        """Compute the magnetic field due to all particles in the far-field in spherical coordinates.

        Arguments:
            theta    theta position (array-like)
            phi      phi position (array-like)
            radius   r position (default: large value)
            source   (bool) include the angular source fields (default: False)
        """
        # TODO better expression far default far-radius
        if radius is None:
            radius = 1e6 * 2 * np.pi / self.material_data.k_b

        return self.H_field(radius, theta, phi, interior=False, source=source, far=True, spherical=True)[1:]

    def cross_sections_per_multipole(self, lmax=None):
        """Compute the scattering, absorption, and extinction cross-section of the cluster per multipole.

        Arguments:
            lmax    (optional) compute scattering for up to lmax terms (defult: self.lmax)
        """
        if lmax is None:
            lmax = self.lmax

        self.solve_cluster_coefficients(lmax)
        p0 = self.source.structure(np.array([self.origin]), self.material_data.k_b, lmax)[0]

        return miepy.flux.cluster_cross_sections(self.p_cluster, p0, self.material_data.k_b)

    def cross_sections(self):
        """Compute the scattering, absorption, and extinction cross-section of the cluster."""
        Cscat = 0
        Cabs = 0
        Cext = 0

        for i in range(self.Nparticles):
            C = self.cross_sections_of_particle(i)
            Cscat += C.scattering
            Cabs += C.absorption
            Cext += C.extinction

        return miepy.flux.cross_sections(Cscat, Cabs, Cext)

    def cross_sections_per_multipole_of_particle(self, i):
        """Compute the scattering, absorption, and extinction cross-section per multipole of a single particle.

        Arguments:
            i    particle index
        """
        return miepy.flux.particle_cross_sections(self.p_scat[i], self.p_inc[i], self.p_src[i], self.material_data.k_b)

    def cross_sections_of_particle(self, i):
        """Compute the scattering, absorption, and extinction cross-section of a single particle.

        Arguments:
            i    particle index
        """
        C = self.cross_sections_per_multipole_of_particle(i)
        return miepy.flux.cross_sections(*[np.sum(A) for A in C])

    def force_on_particle(self, i, source=True):
        """Determine the force on a single particle.

        Arguments:
            i         Particle index
            source    Include the source field (bool, default=True)

        Returns: F[3]
        """
        if source:
            p_inc = self.p_inc
        else:
            p_inc = self.p_inc - self.p_src

        F = miepy.forces.force(
            self.p_scat[i].reshape(-1),
            p_inc[i].reshape(-1),
            self.material_data.k_b,
            self.material_data.eps_b,
            self.material_data.mu_b,
        )

        return F

    def torque_on_particle(self, i, source=True):
        """Determine the torque on a single particle.

        Arguments:
            i         Particle index
            source    Include the source field (bool, default=True)

        Returns: T[3]
        """
        if source:
            p_inc = self.p_inc
        else:
            p_inc = self.p_inc - self.p_src

        T = miepy.forces.torque(
            self.p_scat[i].reshape(-1),
            p_inc[i].reshape(-1),
            self.material_data.k_b,
            self.material_data.eps_b,
            self.material_data.mu_b,
        )

        return T

    def force(self, source=True):
        """Determine the force on every particle.

        Arguments:
            source    Include the source field (bool, default=False)

        Returns: F[N,3]
        """
        if source:
            p_inc = self.p_inc
        else:
            p_inc = self.p_inc - self.p_src

        return miepy.forces.force_all(
            self.p_scat, p_inc,
            self.material_data.k_b,
            self.material_data.eps_b,
            self.material_data.mu_b,
        )

    def torque(self, source=True):
        """Determine the torque on every particle.

        Arguments:
            source    Include the source field (bool, default=False)

        Returns: T[N,3]
        """
        if source:
            p_inc = self.p_inc
        else:
            p_inc = self.p_inc - self.p_src

        return miepy.forces.torque_all(
            self.p_scat, p_inc,
            self.material_data.k_b,
            self.material_data.eps_b,
            self.material_data.mu_b,
        )

    def local_density_of_states(self, enhancement=True):
        """Compute the local density of states (LDOS).

        Arguments:
            enhancement      (bool) if True, return the relative enhancement LDOS (default: True)
        """
        if type(self.source) != miepy.sources.point_dipole:
            raise ValueError(
                f"The source must be a single point dipole to compute the local density of states, not of type '{type(self.source)}'"
            )

        factor = -2 / np.pi * self.material_data.eps_b
        pos = self.source.position + np.array([1e-12, 0, 0])
        E = self.E_field(*pos)
        p = 1j * self.source.E_field(*pos, self.material_data.k_b)

        projection = self.source.direction
        E_comp = np.dot(E, projection)
        p_comp = np.dot(p, projection)

        if enhancement:
            return np.real(1j * E_comp) / np.real(p_comp)
        else:
            return factor * np.real(E_comp * np.conj(p_comp)) / np.abs(p_comp) ** 2

    def microscope(
        self,
        x,
        y,
        z=0,
        magnify=True,
        medium=None,
        orientation=None,
        focal_img=100,
        focal_obj=1,
        theta_obj=np.pi / 2,
        sampling=30,
        source=False,
    ):
        """Create an image of the cluster using a microscope.

        Arguments:
            x              image x-values (array-like)
            y              image y-values (array-like)
            z              z-value of the camera (relative to the focus)
            magnify        If True, magnify the input by the microscope's magnification
            medium         the outer medium of the microscope (default: air)
            orientation    orientation of the microscope (as a quaternion; default +z)
            focal_img      focal length of the imaging lens
            focal_obj      focal length of the objective lens
            theta_obj      maximum collection angle of the objective lens
            sampling       far-field sampling
            source         (bool) include the angular source fields
        """
        if medium is None:
            medium = miepy.materials.air()

        E_angular = partial(self.E_angular, source=source)
        wavelength = self.wavelength
        n1 = self.medium.index(wavelength)
        n2 = medium.index(wavelength)

        scope = miepy.microscope(
            E_angular,
            wavelength,
            n1,
            n2=n2,
            orientation=orientation,
            focal_img=focal_img,
            focal_obj=focal_obj,
            theta_obj=theta_obj,
            sampling=sampling,
        )

        return scope.image(x, y, z_val=z, magnify=magnify)

    def update(self, position=None, orientation=None):
        """Update properties of the particles.

        Arguments:
            position[N,3]     new particle positions
            orientation[N]    new particle orientations (array of quaternions)
        """
        if position is not None:
            self.position = np.array(np.atleast_2d(position), dtype=float)
            for i in range(self.Nparticles):
                self.particles[i].position = self.position[i]

            if self.auto_origin:
                self.origin = np.average(self.position, axis=0)

        if orientation is not None:
            for i in range(self.Nparticles):
                self.particles[i].orientation = orientation[i]
                self.tmatrix[i] = self.particles[i].tmatrix

        self._reset_cluster_coefficients()

        if position is not None or orientation is None:
            self.solve()
        elif position is None and orientation is not None:
            if self.interactions:
                self._solve_interactions()
            else:
                self._solve_without_interactions()

    def solve_cluster_coefficients(self, lmax=None):
        """Solve for the p,q coefficients of the entire cluster around the origin.

        Arguments:
            lmax    (optional) compute scattering for up to lmax terms (default: self.lmax)
        """
        if lmax is None:
            lmax = self.lmax

        self.p_cluster = miepy.cluster_coefficients(
            self.position, self.p_scat, self.material_data.k_b, origin=self.origin, lmax=lmax
        )

    def solve(self, wavelength=None, source=None):
        """Solve for the p,q incident and scattering coefficients.

        Arguments:
            wavelength   wavelength to solve at (default: current wavelength)
            source       source to use (default: current source). If current source is also None, solve the particle's T-matrix instead
        """
        self._solve_source_decomposition()
        if self.interactions:
            self._solve_interactions()
        else:
            self._solve_without_interactions()

    def _reset_cluster_coefficients(self):
        self.p_cluster = None

    def _solve_source_decomposition(self):
        self.p_src[...] = self.source.structure(self.position, self.material_data.k_b, self.lmax)

    def _solve_without_interactions(self):
        self.p_inc[...] = self.p_src
        self._solve_scattered_and_interior()

    def _solve_interactions(self):
        agg_tmatrix = miepy.interactions.particle_aggregate_tmatrix(self.position, self.tmatrix, self.material_data.k_b)
        method = self.method if self.method is not None else miepy.solver.bicgstab
        self.p_inc[...] = miepy.interactions.solve_linear_system(agg_tmatrix, self.p_src, method=method)
        self._solve_scattered_and_interior()

    def _solve_scattered_and_interior(self):
        self.p_scat[...] = np.einsum("naibj,nbj->nai", self.tmatrix, self.p_inc)
        self.p_int[...] = self.p_inc * self.mie_int[:, ::-1, _build_n_index(self.lmax)]

    def _interior_mie_coefficients(self, i):
        """Interior Mie coefficients [2,lmax] of particle i, which must be a sphere."""
        return np.transpose(
            [
                miepy.mie_single.mie_sphere_interior_coefficients(
                    self.particles[i].radius,
                    n,
                    self.material_data.eps[i],
                    self.material_data.mu[i],
                    self.material_data.eps_b,
                    self.material_data.mu_b,
                    self.material_data.k_b,
                    conducting=self.particles[i].conducting,
                )
                for n in range(1, self.lmax + 1)
            ]
        )

    @staticmethod
    def _fill_unknown_fields(F, idx, particle):
        """Set the field F[3,...] to NaN at the points idx within the circumscribing sphere of a non-spherical particle.

        The interior fields are not computed, and the expansion of the scattered fields is only guaranteed to
        converge outside of the circumscribing sphere.
        """
        if np.any(idx):
            F[:, idx] = np.nan
            warnings.warn(
                f"fields within the circumscribing sphere of a {type(particle).__name__} are not available and are set "
                "to NaN. Use mask=True to set them to 0, or interior=False to use the expansion of the scattered "
                "fields, which can be inaccurate there",
                RuntimeWarning,
                stacklevel=3,
            )
