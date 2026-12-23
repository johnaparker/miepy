"""Defines the vsh wave functions and related functions."""

from math import factorial

import numpy as np

from miepy.cpp.vsh_functions import Emn as Emn
from miepy.cpp.vsh_functions import vsh_mode as vsh_mode

from . import special


def get_zn(mode):
    """Determine the zn function for a given mode."""
    if mode is vsh_mode.outgoing:
        return special.spherical_hn
    elif mode is vsh_mode.ingoing:
        return special.spherical_hn_2
    elif mode in (vsh_mode.incident, vsh_mode.interior):
        return special.spherical_jn
    else:
        raise TypeError(f"{mode} is not a valid type of mode")


def get_zn_far(mode):
    """Determine the zn function for a given mode, in the far-field limit."""
    if mode is vsh_mode.outgoing:
        return lambda n, z: np.exp(1j * (z - (n + 1) * np.pi / 2)) / z
    elif mode is vsh_mode.ingoing:
        return lambda n, z: np.exp(-1j * (z - (n + 1) * np.pi / 2)) / z
    elif mode in (vsh_mode.incident, vsh_mode.interior):
        return lambda n, z: np.cos(z - (n + 1) * np.pi / 2) / z
    else:
        raise TypeError(f"{mode} is not a valid type of mode")


def _radial_functions(n, kr, mode):
    """Evaluate the radial dependence of the vsh functions: zn(kr), zn(kr)/kr and [kr*zn(kr)]'/kr."""
    zn = get_zn(mode)

    if mode not in (vsh_mode.incident, vsh_mode.interior):
        H = np.asarray(zn(n, kr))
        return H, H / kr, (H + kr * zn(n, kr, derivative=True)) / kr

    # the regular modes are finite at the origin, where only n = 1 is non-zero
    origin = kr == 0
    kr = np.where(origin, 1, kr)
    limit = 1 / 3 if n == 1 else 0
    H = zn(n, kr)
    Hp = zn(n, kr, derivative=True)

    return (
        np.where(origin, 0, H),
        np.where(origin, limit, H / kr),
        np.where(origin, 2 * limit, (H + kr * Hp) / kr),
    )


# TODO: this whole interface could probably be nicer...
# TODO: specify spherical flag (either in VSH or the N/M functions themselves)
def VSH(n, m, mode=vsh_mode.outgoing):
    """Electric and magnetic vector spherical harmonic function.

         n: int           order
         m: int           degree
         mode: vsh_mode   type of VSH (outgoing, incident)

    returns (N(r,θ,ϕ,k) -> [3,...], M(r,θ,ϕ,k) -> [3,...]), the 3 spherical components
    """
    pi_f = special.pi_func
    tau_f = special.tau_func
    Pnm = special.associated_legendre

    def N(r, theta, phi, k):
        _, H_kr, dH_kr = _radial_functions(n, k * r, mode)
        Pnm_val = Pnm(n, m, np.cos(theta))

        factor = dH_kr * np.exp(1j * m * phi)

        r_comp = n * (n + 1) * Pnm_val * H_kr * np.exp(1j * m * phi)
        theta_comp = tau_f(n, m, theta) * factor
        phi_comp = 1j * pi_f(n, m, theta) * factor

        return np.array([r_comp, theta_comp, phi_comp])

    def M(r, theta, phi, k):
        H, _, _ = _radial_functions(n, k * r, mode)
        factor = H * np.exp(1j * m * phi)

        theta_comp = 1j * pi_f(n, m, theta) * factor
        phi_comp = -1 * tau_f(n, m, theta) * factor
        r_comp = np.zeros_like(theta_comp)

        return np.array([r_comp, theta_comp, phi_comp])

    return N, M


def VSH_far(n, m, mode=vsh_mode.outgoing):
    """Electric and magnetic vector spherical harmonic function in the far field.

         n: int           order
         m: int           degree
         mode: vsh_mode   type of VSH (outgoing, incident)

    returns (N(r,θ,ϕ,k) -> [2,...], M(r,θ,ϕ,k) -> [2,...]), the 2 theta/phi components
    """
    pi_f = special.pi_func
    tau_f = special.tau_func
    zn = get_zn_far(mode)

    def znp(n, z):
        """Derivative of zn in the far-field limit."""
        if mode is vsh_mode.outgoing:
            return 1j * zn(n, z)
        elif mode is vsh_mode.ingoing:
            return -1j * zn(n, z)
        else:
            return -np.sin(z - (n + 1) * np.pi / 2) / z

    def N(r, theta, phi, k):
        factor = znp(n, k * r) * np.exp(1j * m * phi)
        theta_comp = tau_f(n, m, theta) * factor
        phi_comp = 1j * pi_f(n, m, theta) * factor

        return np.array([theta_comp, phi_comp])

    def M(r, theta, phi, k):
        factor = zn(n, k * r) * np.exp(1j * m * phi)
        theta_comp = 1j * pi_f(n, m, theta) * factor
        phi_comp = -tau_f(n, m, theta) * factor

        return np.array([theta_comp, phi_comp])

    return N, M


def vsh_normalization_values(mode, ftype, n, m, r, k):
    """Determine the norm of a given vsh mode.

    Arguments:
        mode: vsh_mode    type of VSH (outgoing, incident)
        ftype             'electric' or 'magnetic'
        n                 vsh order (1, 2, ...)
        m                 vsh orientation (-n, -n+1, ..., n)
        r                 radius
        k                 wavenumber
    """
    zn = get_zn(mode)

    norm = 1j**n * (2 * n + 1) * factorial(n - m) / factorial(n + m)
    zn_val = zn(n, k * r)
    angular_term = 4 * np.pi * n * (n + 1) / np.abs(norm)

    if ftype == "magnetic":
        radial_term = np.abs(zn_val) ** 2
        return angular_term * radial_term

    elif ftype == "electric":
        znp_val = zn(n, k * r, derivative=True)
        radial_term = (np.abs(zn_val + k * r * znp_val) ** 2 + n * (n + 1) * np.abs(zn_val) ** 2) / (k * r) ** 2
        return angular_term * radial_term


def vsh_normalization_values_far(n, m):
    """Determine the norm of a given vsh mode in the far-field.

    Arguments:
        n                 vsh order (1, 2, ...)
        m                 vsh orientation (-n, -n+1, ..., n)
    """
    return 4 * np.pi * n * (n + 1) * factorial(n + m) / ((2 * n + 1) * factorial(n - m))
