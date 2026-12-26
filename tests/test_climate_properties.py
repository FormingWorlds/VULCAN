"""Property tests of the composition that `vulcan.climate` hands to a climate model."""

from __future__ import annotations

import numpy as np
import pytest

from vulcan.climate import map_composition

pytest.importorskip('hypothesis')

from hypothesis import given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]


@pytest.mark.physics_invariant
@settings(max_examples=200, deadline=None, derandomize=True)
@given(
    lacking=st.lists(st.floats(0, 1), min_size=1, max_size=3),
    shared=st.lists(st.floats(0, 1), min_size=2, max_size=3),
)
def test_each_composition_keeps_the_lacking_gases_or_is_refused(lacking, shared):
    """Any shares: lacking gases stay, the others keep their ratio, and the sum is 1.

    Refused are lacking gases that sum to more than 1, and a level that they do not fill where
    VULCAN has no gas.
    """
    current = {f'lacking{i}': np.full(2, x) for i, x in enumerate(lacking)}
    current |= {f'shared{i}': np.full(2, 0.5) for i in range(len(shared))}
    species = [f'shared{i}' for i in range(len(shared))]
    p, rest = np.array([1e6, 1e2]), 1 - sum(lacking)
    args = (p, species, np.array([shared, shared]), p, current)
    if rest < -1e-6 or (rest > 0 and not sum(shared) > 0):
        with pytest.raises(ValueError, match='bar'):
            map_composition(*args)
        return
    out = map_composition(*args)
    for i, x in enumerate(lacking):
        np.testing.assert_array_equal(out[f'lacking{i}'], x)
    np.testing.assert_allclose(sum(out.values()), 1.0, atol=1.1e-6 if rest < 0 else 1e-12)
    for i, x in enumerate(shared):
        ratio = x / sum(shared) if sum(shared) else 0.0
        np.testing.assert_allclose(
            out[f'shared{i}'], max(rest, 0) * ratio, rtol=1e-9, atol=1e-300
        )
