from __future__ import annotations

import re
import subprocess as sp
from pathlib import Path

import numpy as np
import pytest

from vulcan.paths import FASTCHEM_DIR

pytestmark = [pytest.mark.smoke, pytest.mark.timeout(60)]


def test_fastchem_exists():

    # Fastchem dir
    assert Path(FASTCHEM_DIR).exists(), 'The FASTCHEM_DIR does not exist.'
    assert Path(FASTCHEM_DIR).is_dir(), 'The FASTCHEM_DIR is not a directory.'

    # Fastchem executable
    FASTCHEM_EXE = Path(FASTCHEM_DIR) / 'fastchem'
    assert FASTCHEM_EXE.exists(), 'The FC executable does not exist.'
    assert FASTCHEM_EXE.is_file(), 'The FC executable is not a file.'

    # Try running it to check if it is executable
    FASTCHEM_CFG = Path(FASTCHEM_DIR) / 'input' / 'config.input'
    try:
        result = sp.run(
            [str(FASTCHEM_EXE), str(FASTCHEM_CFG)],
            capture_output=True,
            text=True,
            cwd=FASTCHEM_DIR,
            check=True,
        )
    except sp.CalledProcessError as e:
        pytest.fail(f'Running the FC executable failed: {e}\nstderr: {e.stderr}')

    # Check log result
    assert 'Equilibrium calculation (Fastchem) finished.' in result.stdout


@pytest.mark.physics_invariant
@pytest.mark.parametrize('table', ['SNCHOPTi', 'SNCHOTi', 'SNCHOTi_ion'])
def test_fastchem_gives_the_thermal_share_of_excited_nitrogen(table, tmp_path):
    """FastChem reads N(2D) from each table: n(2D) / n(4S) = 10/4 exp(-27665 K / T).

    27665 K is the mean energy of the levels in the NIST Atomic Spectra Database. A record that
    FastChem cannot read leaves N(2D) out of the result without an error.
    """
    temperature = np.array([1500.0, 2000.0, 3000.0])  # K
    np.savetxt(tmp_path / 'tp.dat', np.c_[np.full(3, 1e-6), temperature], header='p(bar) T(K)')
    ion = 'ion' if table.endswith('ion') else 'wo_ion'
    inputs = Path(FASTCHEM_DIR) / 'input'
    text = (inputs / f'parameters_{ion}.dat').read_text()
    text = re.sub(r'input/nasa9_logK_\w+\.dat', f'input/nasa9_logK_{table}.dat', text)
    text = re.sub(r'input/\w*abundances\w*\.dat', 'input/solar_element_abundances.dat', text)
    (tmp_path / 'parameters.dat').write_text(text)
    names = {
        'input/parameters.dat': 'parameters.dat',
        'input/vulcan_TP/vulcan_TP.dat': 'tp.dat',
        'output/vulcan_EQ.dat': 'eq.dat',
        'output/monitor_output.dat': 'monitor.dat',
    }
    config = (inputs / 'config.input').read_text()
    for old, new in names.items():
        assert config.count(old) == 1, old
        config = config.replace(old, str(tmp_path / new))
    (tmp_path / 'config.input').write_text(config)
    command = [str(Path(FASTCHEM_DIR) / 'fastchem'), str(tmp_path / 'config.input')]
    done = sp.run(command, capture_output=True, text=True, cwd=FASTCHEM_DIR, check=True)
    assert 'Neglected' not in done.stdout + done.stderr
    result = np.genfromtxt(tmp_path / 'eq.dat', names=True)
    share = 10 / 4 * np.exp(-27665 / temperature)
    np.testing.assert_allclose(result['N_2D'] / result['N'], share, rtol=1e-3)
