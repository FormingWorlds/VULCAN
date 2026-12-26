# Tutorial: a column that splits hydrogen at the top

What happens to an atmosphere in which light splits H$_2$ at the top? The gas there gets lighter, and mixing must bring the H down again.
This tutorial runs such a column, compares it with the exact answer and shows that the answer does not depend on the length of the time steps.
The whole tutorial takes less than 1 minute.

You need VULCAN in an editable installation ([installation guide](../How-to/installation.md)). FastChem is not needed. The idea behind the law is on
the page [mixing on a pressure grid](../Explanations/mixing.md).

!!! info "What you'll do"
    - Run a small column with free time steps and with short ones
    - Compare the mean molar mass with the exact law
    - See how the difference falls with more layers

---

## 1. Run the column twice

The column is one of the validation cases of VULCAN. It has 40 layers from 10 mbar to 10 microbar at 1500 K, with 85 % of H$_2$ and 15 % of He at
the start. H$_2$ splits only in the top layer, and H joins to H$_2$ only in the bottom layer.

!!! warning "The network of the package changes"
    `small_column.py` writes its network with 1 reaction into the installed package. Before your next model, run VULCAN once
    without the option `-n`, so that it compiles your own network again.

Save these lines as `split.py` in the top-level `VULCAN/` directory and run `python split.py`:

```python
import sys
from pathlib import Path

sys.path.insert(0, 'tests')
import small_column

Path('split').mkdir(exist_ok=True)
small_column.main(
    'split',
    'free:split_at_the_top',
    'short:split_at_the_top:dt_max=1e5:runtime=5e8:count_max=10000',
)
```

Each string has the form `name:column`, followed by any number of `:option=value`. The options are settings of `vulcan.Config`: `dt_max` is the longest step in s, `runtime` the
end time in s and `count_max` the largest number of steps.

VULCAN prints `Integration not completed...` and `Maximal allowed runtime exceeded` for each run. This is expected: the run ends at its time
limit, when the column no longer changes. The result lines are:

```text
free: 523 steps, t = 1.3e+13 s, last step 1.3e+13 s
short: 5430 steps, t = 5.0e+08 s, last step 1.0e+05 s
```

The first run ends with a step of 1.3×10$^{13}$ s, the second one takes steps of at most 10$^5$ s. Each run leaves a file in the folder `split`.

## 2. Compare with the exact law

Mixing carries H$_2$ up and H down, but no net mass. This alone fixes how the mean molar mass $\mu$ changes with the pressure $p$ between the 2 reacting layers
([derivation](../Validation/mixing.md#split-hydrogen-comes-down-by-the-exact-law)). Save these lines as `compare.py` and run them:

```python
import numpy as np
from vulcan.phy_const import Navo

free, short = (np.load(f'split/{name}.npz') for name in ('free', 'short'))

# split: splitting rate of H2 [s-1]; kt: k_B T [erg]; kzz: eddy diffusion [cm2 s-1]
# g: gravity [cm s-2]; heights of the layers [cm]; y: densities [cm-3]; x: mixing ratios
p, mass = free['pressure'], free['mass']  # dyn cm-2, g/mol
mu = free['x'] @ mass
h2 = list(free['species']).index('H2')
split = (free['split'] * free['y'][:, h2] * free['heights'])[-1]  # H2 per cm2 and s
slope = Navo * split * free['kt'] ** 2 / (free['kzz'][0] * free['g'])
law = mu[20] - slope * (1 / p - 1 / p[20])

for j in (0, 10, 20, 30, 38):
    print(f'{p[j] / 1e6:.1e} bar: VULCAN {mu[j]:.4f}, exact {law[j]:.4f} g/mol')
print(f'largest difference of the 2 runs: {np.abs(short["x"] / free["x"] - 1).max():.0e}')
```

```text
1.0e-02 bar: VULCAN 2.3130, exact 2.3131 g/mol
1.7e-03 bar: VULCAN 2.3078, exact 2.3079 g/mol
2.9e-04 bar: VULCAN 2.2773, exact 2.2773 g/mol
4.9e-05 bar: VULCAN 2.0982, exact 2.0973 g/mol
1.2e-05 bar: VULCAN 1.4240, exact 1.4195 g/mol
largest difference of the 2 runs: 2e-09
```

The exact law takes the split H$_2$ and the value of $\mu$ in the middle layer from the run, so the row at 2.9e-04 bar agrees by construction.

The mean molar mass falls from 2.31 g/mol at the bottom to 1.42 g/mol near the top. VULCAN follows the exact law within 0.4 % with 40 layers, and
the 2 runs end in the same state. The last number is round-off and can differ on your computer.

He takes no part in the reactions. Its mixing ratio by number still falls with height, because each H$_2$ that splits adds a particle. Its mass
fraction is the same everywhere. Add these lines to `compare.py` to see it:

```python
he = list(free['species']).index('He')
fraction = free['x'][:, he] * mass[he] / mu
print(f'He by number: {free["x"][0, he]:.3f} at the bottom, {free["x"][-1, he]:.3f} at the top')
print(f'He by mass:   {fraction[0]:.3f} at the bottom, {fraction[-1]:.3f} at the top')
```

```text
He by number: 0.150 at the bottom, 0.081 at the top
He by mass:   0.259 at the bottom, 0.259 at the top
```

## 3. Take more layers

The rest of the difference comes from the thickness of the layers. Save these lines as `finer.py` and run them. They repeat the comparison with 20, 40
and 80 layers:

```python
import sys

sys.path.insert(0, 'tests')
import numpy as np
import small_column
from vulcan.phy_const import Navo

for nz in (20, 40, 80):
    small_column.main('split', f'layers_{nz}:split_at_the_top:nz={nz}')
    run = np.load(f'split/layers_{nz}.npz')
    p, mu, middle = run['pressure'], run['x'] @ run['mass'], nz // 2
    h2 = list(run['species']).index('H2')
    split = (run['split'] * run['y'][:, h2] * run['heights'])[-1]
    slope = Navo * split * run['kt'] ** 2 / (run['kzz'][0] * run['g'])
    law = mu[middle] - slope * (1 / p - 1 / p[middle])
    print(f'{nz} layers: largest difference {100 * np.abs(mu / law - 1)[1:-1].max():.2f} %')
```

Among the other lines you find:

```text
20 layers: largest difference 0.99 %
40 layers: largest difference 0.31 %
80 layers: largest difference 0.09 %
```

With twice the layers the difference falls by a factor of 3 to 4.

**Next steps.** The page [HD 189733 b](../Validation/hd189733b.md) shows the same effect on a real planet. To add a column of your own, copy the function
`split_at_the_top` in `tests/small_column.py` and change its settings.
