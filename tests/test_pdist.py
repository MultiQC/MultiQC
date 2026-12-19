import numpy as np

from multiqc.utils.util_functions import scipy_pdist


def test_pdist_integer_counts() -> None:
    counts = np.array([[0, 0], [3_000_000_000, 4_000_000_000], [0, 4_000_000_000]], dtype=np.int64)
    np.testing.assert_allclose(scipy_pdist(counts), [5e9, 4e9, 3e9])


def test_pdist_unsigned_counts() -> None:
    counts = np.array([[0, 0], [30, 40]], dtype=np.uint8)
    np.testing.assert_allclose(scipy_pdist(counts), [50.0])
