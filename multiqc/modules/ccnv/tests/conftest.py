from collections.abc import Iterator

import pytest

from multiqc import config, report, validation


@pytest.fixture(autouse=True)
def reset_multiqc() -> Iterator[None]:
    """Reset MultiQC global state around each module unit test."""
    report.reset()
    config.reset()
    validation.reset()
    yield
    report.reset()
    config.reset()
    validation.reset()
