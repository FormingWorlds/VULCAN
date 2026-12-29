# Editing or using a different chemical network

VULCAN's chemistry is **not hard-coded**: the network is read from a plain-text file, and the source term and Jacobian are generated from it at runtime (`make_chem_funs.py` writes
`chem_funs.py`). You can switch to a different shipped network or edit one yourself.

!!! note "How the network becomes code"
    On each run (unless you pass `-n`), VULCAN parses the network file and regenerates `chem_funs.py`: the production/loss term `chemdf`, the `Gibbs` reversal function, and the analytic Jacobians. It then checks the network for element conservation and duplicate reactions before integrating.

---

## Available networks

The shipped networks live in **`thermo/`**. The default is
`thermo/CHO_photo_network.txt` (set in `config.py`). The file name encodes what a network
covers and how it is used:

- **Element prefix**: the elements the network spans, e.g. `CHO` (C, H, O), `NCHO` (adds N),
  `SNCHO` (adds S), `PHO` (P, H, O), `TiSNCHO` (N-C-H-O plus TiO/VO kinetics).
- **`_photo_` vs `_thermo_`**: `photo` networks include a photochemistry section;
  `thermo` networks are thermochemistry-only (no photodissociation).
- **`_full`**: a more complete set than the standard variant (e.g.
  `NCHO_full_photo_network.txt` adds more oxidizing species).
- **`_lowT`**: extended with low-temperature rate fits (pair these with
  `use_lowT_limit_rates` in `config.py`).
- **Target/variant suffixes**: `_Jupiter`, `_earth`, `_oxidising`, `_DMS`, `_C3`, `_2024`,
  `_2025`, etc. denote application- or version-specific variants. [4 files do not run as supplied](../Explanations/chemical_networks.md#network-hierarchy). [The two sulfur networks of PROTEUS](../Explanations/chemical_networks.md#the-two-sulfur-networks-of-proteus) compares `SNCHO_photo_network.txt` and `SNCHO_photo_network_2025.txt`.

The main networks, grouped by element coverage:

| Elements | Networks (`thermo/…`) |
|---|---|
| C–H–O | `CHO_photo_network.txt` (default), `CHO_photo_network_lowT.txt`, `CHO_thermo_network.txt` |
| N–C–H–O | `NCHO_photo_network.txt`, `NCHO_full_photo_network.txt`, `NCHO_thermo_network.txt`, `NCHO_photo_network_lowT.txt`, `NCHO_photo_network_lowT_Jupiter.txt`, `NCHO_earth_photo_network.txt`, `NCHO_photo_oxidising_network.txt` |
| S–N–C–H–O | `SNCHO_photo_network.txt`, `SNCHO_full_photo_network.txt`, `SNCHO_photo_network_2024.txt`, `SNCHO_photo_network_2025.txt`, `SNCHO_photo_network_C3.txt`, `SNCHO_DMS_photo_network_Tsai2024.txt` |
| P–H–O | `PHO_full_photo_network.txt` |
| N–C–H–O + Ti/V | `TiSNCHO_photo_network.txt` |
| older C/H/N/O sets | `CRAHCNO_network_old.txt`, `CRAHCNO_network_v3.txt` |
| specialized mechanism | `SO3-H2SO4_mechanism.txt` (S oxidation sub-mechanism, not a standalone network) |

Additional variants live in `thermo/Test_networks/`. The other files in `thermo/` are
**support data, not networks**: `all_compose.txt` (species composition table), `NASA9/`
(thermodynamic polynomials), and `photo_cross/` (UV cross sections).

!!! tip "Confirm a network's elements before using it"
    Set `atom_list` to the elements of the reacting species in the file (see below). The prefix
    does not name all of them: `TiSNCHO_photo_network.txt` also holds vanadium. Look up the
    species in `thermo/all_compose.txt`, which has 1 column per element. The first comment line
    is no guide: `SNCHO_photo_network.txt` and 3 other `SNCHO` networks call themselves N-C-H-O.

    Two gases that do not react are special. List helium only to start from equilibrium with
    your own `He_H` (`use_solar = False`); without the entry, FastChem takes the solar value.
    With `use_solar = False` each element of `atom_list` except hydrogen needs its ratio to
    hydrogen: `Config` has no `Ti_H` and no `V_H`, so set these 2 yourself for the titanium network.
    Leave out the argon of `NCHO_earth_photo_network.txt`: FastChem has none, and the check of
    the element totals fails for an element that starts at zero. This network has no helium
    either, so set `scat_sp = ['H2']`: the default also names `He`, and the run then stops with an error.

---

## Switching networks

The active network and the elements it spans are both set in the `Config` class
(`config.py`). The two **must be consistent**:

```python
self.network   = VULCAN_DIR + 'thermo/CHO_photo_network.txt'   # C, H, O only
self.atom_list = ['H', 'O', 'C']
```

For a richer network, update both, and the corresponding elemental abundances:

```python
self.network   = VULCAN_DIR + 'thermo/NCHO_photo_network.txt'  # adds nitrogen
self.atom_list = ['H', 'O', 'C', 'N']
# make sure N_H (and S_H for an S network, etc.) are set
```

Then run **without** `-n`:

```sh
python run_vulcan.py
```

!!! warning "Keep `atom_list` in sync"
    Initialization, element-conservation checking, and the FastChem equilibrium setup all loop over `atom_list`. If it does not match the elements present in the network (and in the composition file), the run will fail the conservation check or misinitialize abundances.

---

## Network file format

Each two-body thermochemical reaction is one line:

```text
[ Reactant1 + Reactant2 -> Product1 + Product2 ]  A  B  C
```

where `A B C` are the modified-Arrhenius coefficients (called `a n E` in the code), with

$$k = A\,T^{B}\exp(-C/T)$$

and `C` (the activation term) expressed in kelvin. Example:

```text
[ OH + H2 -> H2O + H ]  3.57E-16   1.520   1740.0
[ O  + H2 -> OH  + H ]  8.52E-20   2.670   3160.0
```

!!! note "Reactions are auto-numbered"
    VULCAN **rewrites the network file in place** on each run, prefixing every reaction with a managed integer index (`read_network` in `make_chem_funs.py`). Any leading number you type is overwritten, so just write the `[ ... ] A B C` line and let the code handle indexing. Forward reactions receive odd numbers (1, 3, 5, …).

    With `-n` the file is only read, and the position of a reaction in the file counts, not its printed number. The reactions must stand in the same order as in the file that was compiled, each with a number in front. VULCAN does not check the order.

!!! warning "Stored results of runs with `-n`"
    In VULCAN 26.12.02 and earlier, a run with `-n` can hold wrong rate coefficients of photolysis and photoionisation reactions, because the printed number of such a reaction was taken for its position. This needs a network file with other printed numbers than the compiled one, for example a shipped file that `git checkout` put back. With `SNCHO_photo_network_2025.txt` all 61 photolysis reactions then have a wrong coefficient: that of H2O → H + OH is zero, and each of the others has the coefficient of the reaction above it. A run without `-n` is not affected.

    To check a stored NetCDF file, look at `reaction_type`. A file is affected when a photolysis reaction of the network, for example `H2O -> H + OH`, has the type `thermal` and no second entry of the same equation has the type `photolysis`. Some networks list one equation as a thermal and as a photolysis reaction, such as `H2O2 -> OH + OH` in `CRAHCNO_network_v3.txt`. Correct labels are no proof: when only numbers inside the photolysis section are exchanged, every label is right and the coefficients are wrong. In doubt, run again without `-n`.

### Reaction sections

Reaction types are grouped under comment headers, which the parser uses to switch modes. The
**column format differs by section**:

| Section header | Contents | Numeric columns |
|---|---|---|
| (top, default) | two-body thermochemical reactions | `A B C` (3) |
| `# 3-body` | three-body reactions with a high-pressure limit; `inf 0 0` as `A∞ B∞ C∞` stands for no limit | `A B C  A∞ B∞ C∞` (6) |
| `# 3-body reactions without high-pressure rates` | three-body, low-pressure only; write at most 2 words after the 3 numbers, because the reader stops at a line with 6 or more columns | `A B C` (3) |
| `# special` | hard-coded rate forms (e.g. `OH + CH3 + M -> CH3OH + M`) | — |
| `# condensation` | condensation/evaporation pairs | (set internally) |
| `# radiative` | radiative recombination | `A B C` |
| `# photo` | photodissociation branches | branch index (not Arrhenius) |
| `# ionisation` | photoionization branches | branch index |

---

## Editing the default network

1. Open the network file:
    ```sh
    nano thermo/CHO_photo_network.txt
    ```
2. **Add a reaction** — insert a line in the appropriate section (two-body vs. three-body vs.
   photo), with the right number of coefficient columns for that section:
    ```text
    [ Species1 + Species2 -> Product1 + Product2 ]  A  B  C
    ```
3. **Remove a reaction** — delete its line.
4. **Change rate coefficients** — edit the `A B C` (and `A∞ B∞ C∞` for three-body) values.
5. **Save and run** (without `-n`):
    ```sh
    python run_vulcan.py
    ```
    VULCAN regenerates `chem_funs.py` with your changes.

!!! info "Forward reactions only"
    List only **forward** reactions up to the `# reverse stops` marker. VULCAN computes each reverse rate from the equilibrium constant (`k_reverse = k_forward / K_eq(T)`), so adding a reverse reaction by hand would double-count it. Photodissociation and condensation reactions are not reversed this way.

!!! info "The collision partner M"
    Write `M` on both sides of a reaction that needs a collision partner, such as `H + H + M -> H2 + M`. With `M` on one side only, the forward or the reverse rate lacks the total density as a factor and the network does not relax to [chemical equilibrium](../Validation/chemical_rates.md#reactions-balance-at-chemical-equilibrium).

---

## Adding new species

A new species needs thermodynamic data (for the equilibrium/reversal machinery) and an entry
in the composition file.

### 1. NASA-9 thermodynamic data

Create `thermo/NASA9/<SPECIES>.txt` (the filename must match the species name used in the
network). VULCAN loads it with `np.loadtxt`, flattens it, and reads coefficients **`[0:10]` as the low-temperature range and `[10:20]` as the high-temperature range** (`make_Gibbs`), so the file must contain **both** ranges; 20 values total. Each range is laid out as:

```text
a1 a2 a3 a4 a5
a6 a7 0. a8 a9
```

The first range must be the one that ends at 1000 K and the second the one that starts there.
Some rows of the bulk tables begin with a range from 50 to 200 K: leave it out.

The line above the numbers of a range gives how many powers of the temperature it uses and then
lists them. `a1` to `a7` belong to the powers -2 to 4: put each number at its power and 0 at the
others. For example, `C4H9.txt` uses the 5 powers 0 to 4, so `a1` and `a2` are 0.

!!! note
    Mind the `0.` placeholder between `a7` and `a8` in each range. Copy the layout from an existing file. In the bulk tables `thermo/NASA9/nasa9_2002_E.txt` and `new_nasa9.TXT` the placeholder can be blank and 2 numbers can touch, so put a space between all numbers.

The [check of the species files](../Validation/chemical_rates.md#molecules-have-the-heat-data-of-the-nasa-table)
compares your file with the row of the gas in `nasa9_2002_E.txt`. The names below are in
`tests/test_make_chem_funs.py`.

- If the table has another name for the gas, add it to `TABLE_NAMES`.
- If the table has no row for the gas, there is nothing to add. The test then only checks that
  the 2 ranges meet at 1000 K.
- If your file follows another source and is outside the limits, add it to `KNOWN_DIFFERENCES`,
  with the reason and the start of the source row, long enough to fit only 1 row of the 2 tables.
  If the source has no row there, put `None` in place of the row, and add $G/RT$ of your file
  minus that of the table to `NO_SOURCE_ROW`, at the temperatures of `TABLE_T`.

The plot of the check shows the gases of `KNOWN_DIFFERENCES` that are in a network file directly
in `thermo/`. If you add one, run the test with `--validation-plots`, commit both plots and
correct the number of gases in their descriptions on the Validation page.

### 2. Composition (element) entry

Add the species to the composition file (`COM_FILE`, by default `thermo/all_compose.txt`),
giving its per-element atom counts, charge (`e`), and molar mass. Match the existing column
order exactly:

```text
species         H   O   C   He  N   S   P   Na  K   Si  Fe  Ar  Ti  V   Mg  Ca  e   mass
H2O             2   1   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   18.016
```

This file drives the element-conservation check, so an incorrect atom count will be caught at startup.

### 3. (Photodissociating species only) cross sections

A species that appears in the `# photo` section also needs photoabsorption / dissociation
cross sections and branching ratios under `thermo/photo_cross/<SPECIES>/` (read by
`op.ReadRate.make_bins_read_cross`). Without them the run stops with a
`Missing the cross section from <SPECIES>` error.

### 4. Run

```sh
python run_vulcan.py
```

---

!!! warning "Editing networks requires understanding the chemistry"
    Reverse rates and element balance depend on the network being physically consistent. Start from an existing network, make small changes, and confirm the element-conservation and duplicate checks pass before trusting the results.