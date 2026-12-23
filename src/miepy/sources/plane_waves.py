"""plane wave sources."""

import numpy as np

import miepy
from miepy.sources import polarized_propagating_source
from miepy.vsh.special import pi_func, tau_func


class plane_wave(polarized_propagating_source):
    def __init__(self, polarization, amplitude=1, phase=0, theta=0, phi=0, standing=False):
        """Create a plane-wave source. Default arguments provide a unit-amplitude, zero-propagating wave.

        Arguments:
            polarization[2]      (TM, TE) values representing the polarization
            theta                theta spherical angle of k-vector
            phi                  phi spherical angle of k-vector
            amplitude            electric field amplitude E0
            phase                phase factor
        """
        polarized_propagating_source.__init__(
            self,
            polarization=polarization,
            amplitude=amplitude,
            phase=phase,
            origin=None,
            theta=theta,
            phi=phi,
            standing=standing,
        )

    def __repr__(self):
        return f"plane_wave(polarization={self.polarization}, amplitude={self.amplitude}, theta={self.theta}, phi={self.phi})"

    @classmethod
    def from_string(cls, polarization, direction="z", amplitude=1, phase=0, standing=False):
        """Create a plane wave from string values for the polarization and direction.

        Arguments:
            polarization     x, y, or z
            direction        x, y, z, -x, -y, or -z
            amplitude        electric field amplitude E0
            phase            phase factor
        """
        if direction in ["z", "+z"]:
            theta = 0
            phi = 0
        elif direction == "-z":
            theta = np.pi
            phi = 0
        elif direction in ["x", "+x"]:
            theta = np.pi / 2
            phi = 0
        elif direction == "-x":
            theta = np.pi / 2
            phi = np.pi
        elif direction in ["y", "+y"]:
            theta = np.pi / 2
            phi = np.pi / 2
        elif direction == "-y":
            theta = np.pi / 2
            phi = 3 * np.pi / 2
        else:
            raise ValueError(
                f"'{direction}' is not a valid direction of propagation. Use one of ['x', 'y', 'z', '-x', '-y', '-z']"
            )

        if polarization == direction[-1]:
            raise ValueError("polarization cannot be the same as the direction of propagation")

        if polarization in ("x", "y", "z"):
            # (TM, TE) components of the unit vector along +x, +y, or +z
            _, n_tm, n_te = miepy.coordinates.sph_basis_vectors(theta, phi)
            axis = "xyz".index(polarization)
            pol = np.round([n_tm[axis], n_te[axis]])
        elif polarization == "rhc":
            pol = [1, 1j]
        elif polarization == "lhc":
            pol = [1, -1j]
        else:
            raise ValueError(f"'{polarization}' is not a valid polarization. Use one of ['x', 'y', 'z', 'rhc', 'lhc']")

        return cls(polarization=pol, theta=theta, phi=phi, amplitude=amplitude, phase=phase, standing=standing)

    def E_field(self, x1, x2, x3, k, far=False, spherical=False):
        if spherical:
            theta, phi = x2, x3
            x1, x2, x3 = miepy.coordinates.sph_to_cart(x1, x2, x3)

        amp = (
            self.amplitude
            * np.exp(1j * k * (self.k_hat[0] * x1 + self.k_hat[1] * x2 + self.k_hat[2] * x3))
            * np.exp(1j * self.phase)
        )
        pol = self.n_tm * self.polarization[0] + self.n_te * self.polarization[1]

        E = np.einsum("i...,...->i...", pol, amp)
        if spherical:
            E = miepy.coordinates.vec_cart_to_sph(E, theta, phi)

        return E

    def H_field(self, x1, x2, x3, k, far=False, spherical=False):
        if spherical:
            theta, phi = x2, x3
            x1, x2, x3 = miepy.coordinates.sph_to_cart(x1, x2, x3)

        amp = (
            self.amplitude
            * np.exp(1j * k * (self.k_hat[0] * x1 + self.k_hat[1] * x2 + self.k_hat[2] * x3))
            * np.exp(1j * self.phase)
        )
        pol = self.n_te * self.polarization[0] - self.n_tm * self.polarization[1]

        H = np.einsum("i...,...->i...", pol, amp)
        if spherical:
            H = miepy.coordinates.vec_cart_to_sph(H, theta, phi)

        return H

    def structure(self, position, k, lmax):
        position = np.asarray(position)
        theta, phi, polarization = self._principal_angles()

        Nparticles = len(position)
        rmax = miepy.vsh.lmax_to_rmax(lmax)

        # Precompute mode-dependent constants (rmax C++ calls, not N*rmax)
        pi_vals = np.empty(rmax)
        tau_vals = np.empty(rmax)
        Emn_vals = np.empty(rmax)
        m_vals = np.empty(rmax, dtype=int)

        for i, n, m in miepy.mode_indices(lmax):
            pi_vals[i] = pi_func(n, m, theta)
            tau_vals[i] = tau_func(n, m, theta)
            Emn_vals[i] = np.abs(miepy.vsh.Emn(m, n))
            m_vals[i] = m

        # Vectorize over all particles via broadcasting
        phases = k * (position @ self.k_hat) + self.phase           # [N]
        exp_factors = (self.amplitude
            * np.exp(1j * (phases[:, None] - m_vals * phi))
            * Emn_vals)                                              # [N, rmax]

        p_src = np.empty([Nparticles, 2, rmax], dtype=complex)
        p_src[:, 0, :] = exp_factors * (tau_vals * polarization[0]
                                         - 1j * pi_vals * polarization[1])
        p_src[:, 1, :] = exp_factors * (pi_vals * polarization[0]
                                         - 1j * tau_vals * polarization[1])

        return p_src

    def _principal_angles(self):
        """Return the equivalent (theta, phi, polarization) with theta in the range [0, pi]."""
        theta = np.mod(self.theta, 2 * np.pi)
        if theta <= np.pi:
            return theta, self.phi, self.polarization

        # the TM and TE unit vectors both change sign
        return 2 * np.pi - theta, self.phi + np.pi, -self.polarization

    def _delta_function(self, theta, phi, polarization):
        """Angular components [2,...] of a plane wave: infinite along the direction of propagation, otherwise 0."""
        theta, phi = np.broadcast_arrays(theta, phi)
        theta_0, phi_0, _ = self._principal_angles()

        idx = theta == theta_0
        if theta_0 not in (0, np.pi):
            idx = idx & np.isclose(np.exp(1j * phi), np.exp(1j * phi_0), rtol=0, atol=1e-12)

        E = np.zeros((2,) + theta.shape, dtype=complex)
        for i in range(2):
            if polarization[i] != 0:
                E[i, idx] = np.inf

        return E

    def angular_spectrum(self, theta, phi, k):
        return self._delta_function(theta, phi, self.polarization)

    # TODO: implement origin
    def E_angular(self, theta, phi, k, radius=None, origin=None):
        return self.angular_spectrum(theta, phi, k)

    # TODO: implement origin
    def H_angular(self, theta, phi, k, radius=None, origin=None):
        return self._delta_function(theta, phi, self.polarization[::-1])

    def reflect(self, interface, medium, wavelength):
        theta = np.pi - self.theta
        phi = self.phi
        k = 2 * np.pi * medium.index(wavelength) / wavelength
        phase = self.phase + 2 * k * self.k_hat[2] * interface.z

        r_parallel, r_perp = interface.reflection_coefficients(self.theta, wavelength, medium)

        a_theta = r_parallel * self.polarization[0]
        a_phi = r_perp * self.polarization[1]
        polarization = [a_theta, a_phi]
        amplitude = np.linalg.norm(polarization) * self.amplitude

        if amplitude == 0:
            polarization = self.polarization

        return plane_wave(polarization=polarization, theta=theta, phi=phi, amplitude=amplitude, phase=phase)

    def transmit(self, interface, medium, wavelength):
        m = interface.get_relative_index(wavelength, medium)

        theta = interface.transmission_angle(self.theta, wavelength, medium)
        phi = self.phi
        k = 2 * np.pi * medium.index(wavelength) / wavelength
        phase = self.phase + k * (self.k_hat[2] - m * np.cos(theta)) * interface.z

        t_parallel, t_perp = interface.transmission_coefficients(self.theta, wavelength, medium)

        a_theta = t_parallel * self.polarization[0]
        a_phi = t_perp * self.polarization[1]
        polarization = [a_theta, a_phi]
        amplitude = np.linalg.norm(polarization) * self.amplitude

        if amplitude == 0:
            polarization = self.polarization

        return plane_wave(polarization=polarization, theta=theta, phi=phi, amplitude=amplitude, phase=phase)
