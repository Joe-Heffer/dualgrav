"""Fixed vertical gravitational potentials.

Near the Sun, gravity perpendicular to the Galactic plane comes mostly from the
thin sheet of stars and gas (the disc). Dark matter adds a smaller part, treated
here as having the same density at every height.
"""

from dataclasses import dataclass
from typing import Protocol, Self

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.units import KMS_TO_PC_PER_MYR, G


class Potential(Protocol):
    """Anything that gives a vertical acceleration and potential."""

    def acceleration(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the vertical acceleration in pc/Myr² at height z in pc."""
        ...

    def potential(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the potential in pc²/Myr² at height z in pc."""
        ...


@dataclass(frozen=True)
class DiscHaloPotential:
    """A disc with a sech² density profile, plus a halo of uniform density.

    Attributes:
        surface_density: Total disc surface density in M⊙/pc².
        scale_height: Disc scale height in pc.
        halo_density: Dark matter density in M⊙/pc³.
    """

    surface_density: float = 53.0
    scale_height: float = 250.0
    halo_density: float = 0.0084

    def acceleration(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the vertical acceleration in pc/Myr² at height z in pc."""
        z = np.asarray(z, dtype=float)
        disc = 2 * np.pi * G * self.surface_density * np.tanh(z / self.scale_height)
        halo = 4 * np.pi * G * self.halo_density * z
        return -disc - halo

    def potential(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the potential in pc²/Myr², which is zero at the plane."""
        z = np.asarray(z, dtype=float)
        x = z / self.scale_height
        # ln cosh x, written so that it does not overflow far from the plane.
        ax = np.abs(x)
        log_cosh = ax + np.log1p(np.exp(-2.0 * ax)) - np.log(2.0)
        disc = 2 * np.pi * G * self.surface_density * self.scale_height * log_cosh
        halo = 2 * np.pi * G * self.halo_density * z**2
        return disc + halo


@dataclass(frozen=True)
class KuijkenGilmorePotential:
    """The form of Kuijken and Gilmore, used by Banik et al. (2017).

    The disc has density Σ h² / 2(z² + h²)^(3/2), so its pull is that of a sheet
    seen from a distance h. The halo has uniform density.

    Attributes:
        surface_density: Total disc surface density in M⊙/pc².
        scale_height: Disc scale height h in pc.
        halo_density: Dark matter density in M⊙/pc³.
    """

    surface_density: float = 48.4
    scale_height: float = 435.0
    halo_density: float = 0.0114

    def acceleration(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the vertical acceleration in pc/Myr² at height z in pc."""
        z = np.asarray(z, dtype=float)
        disc = self.surface_density * z / np.hypot(z, self.scale_height)
        return np.asarray(-2 * np.pi * G * (disc + 2 * self.halo_density * z))

    def potential(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the potential in pc²/Myr², which is zero at the plane."""
        z = np.asarray(z, dtype=float)
        h = self.scale_height
        # √(z² + h²) - h, written so that it does not lose digits near the plane.
        disc = self.surface_density * z**2 / (np.hypot(z, h) + h)
        return np.asarray(2 * np.pi * G * (disc + self.halo_density * z**2))

    def disc_density(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the disc's density in M⊙/pc³ at height z in pc."""
        z, h = np.asarray(z, dtype=float), self.scale_height
        return np.asarray(self.surface_density * h**2 / 2 / np.hypot(z, h) ** 3)

    @classmethod
    def from_frequencies(
        cls,
        omega1_kms_kpc: float,
        scale_height_pc: float,
        omega2_kms_kpc: float,
    ) -> Self:
        """Build a potential from Li and Widrow (2021) frequency parameters.

        Converts ω₁ and ω₂ from km/s/kpc to Myr⁻¹ to match Eq. (10) and (14)
        of Li and Widrow (2021, arXiv:2101.07080):
        ψ(z) = ω₁² D (√(z² + D²) - D) + ½ ω₂² z².

        Args:
            omega1_kms_kpc: Disc frequency parameter ω₁ in km/s/kpc (≥ 0).
            scale_height_pc: Disc scale height D in pc (> 0).
            omega2_kms_kpc: Halo frequency parameter ω₂ in km/s/kpc (≥ 0).
        """
        if omega1_kms_kpc < 0.0 or omega2_kms_kpc < 0.0:
            raise ValueError("omega1_kms_kpc and omega2_kms_kpc must be non-negative.")
        if scale_height_pc <= 0.0:
            raise ValueError("scale_height_pc must be positive.")
        freq_to_myr = KMS_TO_PC_PER_MYR / 1000.0
        w1 = omega1_kms_kpc * freq_to_myr
        w2 = omega2_kms_kpc * freq_to_myr
        surface_density = w1**2 * scale_height_pc / (2.0 * np.pi * G)
        halo_density = w2**2 / (4.0 * np.pi * G)
        return cls(
            surface_density=float(surface_density),
            scale_height=float(scale_height_pc),
            halo_density=float(halo_density),
        )
