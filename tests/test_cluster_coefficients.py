"""test cluster scattering coefficients for a monomer and dimer."""

import numpy as np
from tqdm import tqdm

import miepy

nm = 1e-9
wavelengths = np.linspace(300 * nm, 1000 * nm, 5)


def test_cross_section_methods_monomer(plot=False):
    """Test two cross-section methods for a single particle (monomer)."""
    C1 = np.zeros_like(wavelengths)
    C2 = np.zeros([len(wavelengths), 2, 2])

    for i, wavelength in enumerate(tqdm(wavelengths)):
        cluster = miepy.sphere_cluster(
            position=[0, 0, 0],
            radius=75 * nm,
            material=miepy.constant_material(3.7**2),
            source=miepy.sources.plane_wave.from_string(polarization="x"),
            lmax=2,
            wavelength=wavelength,
        )

        C1[i] = cluster.cross_sections().scattering
        C2[i] = cluster.cross_sections_per_multipole().scattering
    C2_sum = np.sum(C2, axis=(1, 2))

    if not plot:
        L2 = np.linalg.norm(C1 - C2_sum) / C1.shape[0]
        avg = np.average(C1 + C2_sum) / 2
        print(L2, avg)
        assert L2 < 1e-4 * avg
    else:
        plt.figure()
        plt.plot(wavelengths / nm, C1, label="total scattering")
        plt.plot(wavelengths / nm, C2_sum, "o", label="total scattering")
        plt.plot(wavelengths / nm, C2[:, 0, 0], label="eD")
        plt.plot(wavelengths / nm, C2[:, 1, 0], label="mD")
        plt.plot(wavelengths / nm, C2[:, 0, 1], label="eQ")
        plt.plot(wavelengths / nm, C2[:, 1, 1], label="mQ")

        plt.legend()


def test_cross_section_methods_dimer(plot=False):
    """Test two cross-section methods for a dimer."""
    C1 = np.zeros_like(wavelengths)
    C2 = np.zeros([len(wavelengths), 2, 4])
    separation = 200 * nm

    for i, wavelength in enumerate(tqdm(wavelengths)):
        cluster = miepy.sphere_cluster(
            position=[[-separation / 2, 0, 0], [separation / 2, 0, 0]],
            radius=75 * nm,
            material=miepy.constant_material(3.7**2),
            source=miepy.sources.plane_wave.from_string(polarization="x"),
            lmax=2,
            wavelength=wavelength,
        )

        C1[i] = cluster.cross_sections().scattering
        C2[i] = cluster.cross_sections_per_multipole(lmax=4).scattering
    C2_sum = np.sum(C2, axis=(1, 2))

    if not plot:
        L2 = np.linalg.norm(C1 - C2_sum) / C1.shape[0]
        avg = np.average(C1 + C2_sum) / 2
        print(L2, avg)
        assert L2 < 1e-3 * avg
    else:
        plt.figure()

        plt.plot(wavelengths / nm, C1, label="total scattering")
        plt.plot(wavelengths / nm, C2_sum, "o", label="total scattering")
        plt.plot(wavelengths / nm, C2[:, 0, 0], label="eD")
        plt.plot(wavelengths / nm, C2[:, 1, 0], label="mD")
        plt.plot(wavelengths / nm, C2[:, 0, 1], label="eQ")
        plt.plot(wavelengths / nm, C2[:, 1, 1], label="mQ")

        plt.legend()


def test_cross_section_methods_hex_array(plot=False):
    """Test cluster multipole decomposition for a 7-particle hexagonal array.

    Regression test: cluster_coefficients overflow for N>2
    at optical-binding separations (kr ~ 6). Uses Au spheres at 500nm
    spacing in water — the exact configuration that triggered the overflow.
    """
    separation = 500 * nm
    hex_pos = [[0, 0, 0]]
    for angle in np.linspace(0, 2 * np.pi, 6, endpoint=False):
        hex_pos.append([separation * np.cos(angle), separation * np.sin(angle), 0])

    medium = miepy.constant_material(index=1.33)
    test_wavelengths = np.linspace(500 * nm, 800 * nm, 4)
    lmax_cluster = 9
    C1 = np.zeros(len(test_wavelengths))
    C2 = np.zeros([len(test_wavelengths), 2, lmax_cluster])

    for i, wavelength in enumerate(tqdm(test_wavelengths)):
        cluster = miepy.sphere_cluster(
            position=hex_pos,
            radius=75 * nm,
            material=miepy.materials.Au(),
            source=miepy.sources.plane_wave(polarization=[1, 0]),
            wavelength=wavelength,
            lmax=3,
            medium=medium,
            origin="auto",
        )

        C1[i] = cluster.cross_sections().scattering
        C2[i] = cluster.cross_sections_per_multipole(lmax=lmax_cluster).scattering
    C2_sum = np.sum(C2, axis=(1, 2))

    if not plot:
        L2 = np.linalg.norm(C1 - C2_sum) / C1.shape[0]
        avg = np.average(C1 + C2_sum) / 2
        print(L2, avg)
        assert L2 < 1e-2 * avg
    else:
        plt.figure()
        plt.plot(test_wavelengths / nm, C1, label="total scattering")
        plt.plot(test_wavelengths / nm, C2_sum, "o", label="total scattering (multipole)")
        plt.legend()


if __name__ == "__main__":
    import matplotlib.pyplot as plt

    test_cross_section_methods_monomer(plot=True)
    test_cross_section_methods_dimer(plot=True)
    test_cross_section_methods_hex_array(plot=True)
    plt.show()
