"""Property tests of the composition that `vulcan.climate` hands to a climate model."""

from __future__ import annotations

import numpy as np
import pytest

from vulcan.climate import map_composition

pytest.importorskip('hypothesis')

from hypothesis import example, given, settings  # noqa: E402
from hypothesis import strategies as st  # noqa: E402

pytestmark = [pytest.mark.unit, pytest.mark.timeout(30)]

SMALLEST = np.finfo(float).tiny
share = st.floats(0, 1)
level = st.tuples(st.tuples(share, share), st.tuples(share, share, share))


@pytest.mark.physics_invariant
@settings(max_examples=300, deadline=None, derandomize=True)
@given(levels=st.lists(level, min_size=2, max_size=3))
@example(levels=[((0.0, 0.0), (0.0, 0.0, 2.3e-308)), ((0.1, 0.2), (0.3, 0.2, 0.0))])
@example(levels=[((0.7, 0.3 + 5e-7), (0.2, 0.0, 0.0)), ((0.9, 0.1 - 5e-7), (0.0, 0.0, 0.0))])
def test_each_composition_keeps_the_lacking_gases_or_is_refused(levels):
    """Any shares: lacking gases stay, the others keep their ratio, and the sum is 1.

    Each level has 2 gases that VULCAN lacks and 3 that it has. Refused are lacking gases that
    sum to more than 1 + 1e-6, and a level that they do not fill where VULCAN has no gas, or
    less than the smallest normal number.
    """
    p = np.geomspace(1e6, 1e2, len(levels))
    lacking, shared = (np.array(x) for x in zip(*levels))
    current = {f'lacking{i}': x for i, x in enumerate(lacking.T)}
    current |= {f'shared{i}': np.full(p.size, 0.5) for i in range(3)}
    args = (p, [f'shared{i}' for i in range(3)], shared, p, current)
    kept, total = lacking.sum(axis=1), shared.sum(axis=1)
    if np.any(kept > 1 + 1e-6) or np.any((kept < 1 - 1e-6) & (total < SMALLEST)):
        with pytest.raises(ValueError, match='bar'):
            map_composition(*args)
        return
    out = map_composition(*args)
    np.testing.assert_allclose(sum(out.values()), 1.0, rtol=0, atol=1e-12)
    for i, x in enumerate(lacking.T):
        np.testing.assert_allclose(out[f'lacking{i}'], x, rtol=1.1e-6)
        np.testing.assert_array_equal(out[f'lacking{i}'][kept < 1 - 1e-6], x[kept < 1 - 1e-6])
    rest = np.where(total < SMALLEST, 0.0, np.maximum(1 - kept, 0))
    for i, x in enumerate(shared.T):
        ratio = np.divide(x, total, out=np.zeros(p.size), where=total > 0)
        np.testing.assert_allclose(out[f'shared{i}'], rest * ratio, rtol=1e-9, atol=1e-300)
