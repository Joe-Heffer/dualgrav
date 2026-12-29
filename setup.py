"""Build configuration for the dualgrav C99 acceleration kernels."""

import sys

from setuptools import Extension, setup


def _compile_and_link_args() -> tuple[list[str], list[str], list[str]]:
    """Return compiler flags, linker flags and libraries for this platform."""
    if sys.platform.startswith("linux"):
        return ["-O3", "-std=c99", "-fopenmp"], ["-fopenmp"], ["m"]
    if sys.platform == "win32":
        return ["/O2"], [], []
    return ["-O3", "-std=c99"], [], ["m"]


compile_args, link_args, libraries = _compile_and_link_args()

setup(
    ext_modules=[
        Extension(
            "dualgrav._kernels",
            sources=["src/dualgrav/_kernels.c"],
            extra_compile_args=compile_args,
            extra_link_args=link_args,
            libraries=libraries,
        )
    ]
)
