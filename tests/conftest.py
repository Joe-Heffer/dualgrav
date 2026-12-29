"""Settings for the whole test suite."""

import os

# Parallel test workers already use every processor. Threads inside each worker
# would compete for them and slow the whole run. This runs before any test
# imports the libraries that read these variables.
if "PYTEST_XDIST_WORKER" in os.environ:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
