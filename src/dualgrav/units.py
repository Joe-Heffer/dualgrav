"""Physical constants and unit conversions."""

KMS_TO_PC_PER_MYR = 1.0227
"""One km/s in pc/Myr. Divide by it to turn pc/Myr² into km/s/Myr."""

G = 4.30091e-3 * KMS_TO_PC_PER_MYR**2
"""Gravitational constant in pc³/M⊙/Myr²."""
