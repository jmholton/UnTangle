# wE version 2: what it computes, and how to use it in your own software

`wE_v2.py` (this directory) is a Python port of `molprobify_v2.com`, the version-2 weighted energy of the Untangle Challenge
(1aho / has5003). It reproduces the tcsh scorer's wE to the printed digit (validation below). This file gives the complete
formula, so you can also compute wE v2 from your own geometry code without phenix.

- **Source of truth:** octamus1 `/petabyte/home/jamesh/projects/build_challenge/1aho/claude_numbers/wE_v2/molprobify_v2.com`
  (md5 `c22fbbe7`, 9 Dec 2026 own H by default; `f0e8da1d` (6 Dec polynomial-free `pnn=blend` + `occw=1` + `nbN=bonds`) /
  `9ac4d200` / `7f4b6fdf` / `ae036bcb` / `e247bc5f` / `fe6e46ab` / `c461987c` before; copy: `erudition/molprobify_v2.com`,
  `molprobify_v2.csh`). Python scorer: `wE_v2.py` (md5 `7d1ee1c5`; `64552af0` / `53108602` before). `molprobify_v2.com` is
  a copy of the Challenge scorer `/petabyte/home/jamesh/Develop/molprobify_runme.com` (v1, md5 9397c563 since the 24 Nov chain
  fix; da46cf17 before) with the revisions below.
- **Evidence and history:** `NUMBERS.md` `[N:wE-v2]` (tests on the Challenge models, calibration of every constant).
- **Status:** the official Challenge number is still v1 (`molprobify_runme.com`, "weighted energy (wE)"). v2 is an
  exploration scorer; the counter-fit session uses it as its factory scorer since 15 Nov 2026. Say which one you report.

## Quick start

```bash
# scores in-process via mmtbx under phenix.python (~5.5 s/model; falls back to phenix CLI subprocesses if keep=1 or workdir=DIR)
phenix.python wE_v2.py model.pdb [model2.pdb ...] [ligand.cif ...] [key=value ...]
# score outputs you already have (no phenix needed; ~0.38 s on 1aho; the pdb is read only for occupancies)
python3 wE_v2.py model.pdb geo=model.geo rama=ramalyze.log rota=rotalyze.log cbdev=cbetadev.log coot=molprobity_coot.py
# extras: items=items.txt (every weighted item), json=out.json, workdir=DIR keep=1 (run CLI phenix and keep outputs), backend=mmtbx|cli, jobs=3
```

```python
import wE_v2
r = wE_v2.score_model('model.pdb')                                  # in-process mmtbx under phenix.python
rs = wE_v2.score_models(['m1.pdb', 'm2.pdb'])                       # batch scoring in one warm process
ms = wE_v2.ModelScorer('template.pdb')                              # build topology/restraints once (~1.7-2.7 s)
r = ms.score_sites(new_sites_cart)                                  # ~3.7 s with Probe, ~1.6 s with include_clashes=False
r = wE_v2.score_files(pdb, geo, rama, rota, cbdev, coot)            # existing outputs (~0.38 s)
r['wE']; r['terms']['RAMA']; r['items'][:10]; r['nb_phys']
r = wE_v2.score_items(items, averages, clashes)                     # your own deviates (see "The formula")
```

The last line printed is `weighted energy (wE): X`, as in the tcsh scorer, so existing log parsers work (in multi-PDB batch mode
each model prints `=== <pdb> ===` followed by its table and `weighted energy (wE): X`, and `json=` writes a list of summaries).
Needs only the Python 3.6+ standard library for `score_files`, `score_items`, and `backend=cli`. On octamus1 nodes there is no
`python3`: use `/petabyte/home/programs/phenix-2.1rc2-6037/phenix_bin/phenix.python` (also the phenix on the default PATH there).

Options (defaults are the tcsh defaults): `nbmode=occ|bonds|stat|physical|both`, `nbN=bonds|occ|vdw120|vdw100`,
`nbratio=3.5`, `nboutw=0|1`, `nbphysw=0.0`, `cbsigma=0.032`, `cbdof=3|2`, `cbmode=lovell|cdl`, `clashmode=probe|smooth|none`,
`clashsplit=0|1`, `occw=1|0`, `nscale=1.0`, `stable=0|1`, `v20=0|1` (`legacy=0|1`), `pnn=blend|exact|soft|blend_poly`,
`p0=0.0027` (`pnn_p0=`, `0 < p0 <= 1`), `csda=0.6`, `cdl=True|False`, `cdl_interp=0|1`, `ridingh=0|1`, `idealeff=FILE`, `drop=CATS`,
`ignore=ARGH[,HOHH,HBON]`,
`nbP0=1.045e-3`, `nbk=0.667`, `sigomega=4.01398721805631`, `round=1|0` (`round_numbers=True|False`), `backend=auto|mmtbx|cli`,
`jobs=1..5` (concurrent subprocesses when `backend=cli`). Invalid option names, invalid option values, unknown positional
arguments, incomplete `score_files` CLI inputs (`geo=`, `rama=`, `rota=`, `cbdev=`), or single-model output options
(`workdir=`, `items=`, `fullgeo=`, `clashes=`, `cbdevlog=`, `outprefix=`) combined with multiple PDB files raise a `ValueError`
(API) or exit non-zero (CLI). `overridefile=FILE` (and any `override*=` key) and counter-fit's files are described under
"Counter-fit files and overrides" below; legacy (`v20=1`) and smooth trajectory options (`stable=1`, `nscale=`, `occw=`,
`clashmode=`, `nbphysw=`, `cbmode=`) are described under "Presets and stabilization options". Not ported: the refmac/phenix
fudge-restraint files (`writefudge`), Amber rst7 input, and the R-factor columns of `_score.txt`; none of them enters wE.

### Python API, return schema, and runtime behaviour

- `score_model(pdb, cifs=(), workdir=None, keep=False, fullgeo=None, clashes=None, cbdevlog=None, outprefix=None, **opts)` —
  with `backend='auto'` (default), runs everything in-process through `mmtbx` when imported under `phenix.python` (unless
  `workdir` or `keep` is set), including `overridefile=`, `cdl_interp=0|1`, and writing counter-fit's `fullgeo`/`clashes`/`cbdevlog`
  files, eliminating 5 subprocess startups and duplicate `pdb_interpretation`/MolProbity/CaBLAM passes while matching
  `molprobify_v2.com` and `code_v2/molprobify_runme.com` to the printed digit and byte. With `backend='cli'` (or `workdir`/`keep`),
  runs the five Phenix CLI programs (`jobs=N` runs up to `N` concurrently, heaviest first); on Linux when neither `workdir` nor
  `TMPDIR`/`TEMP`/`TMP` is set, temporary runs go under `/dev/shm/$USER/wE_v2_*` (avoiding node-local `/tmp`). Reusing an
  existing `workdir` unlinks prior logs/`.geo`/`molprobity_coot.py` before running. Non-zero exit codes from `ramalyze`,
  `rotalyze`, `cbetadev`, or `geometry_minimization` raise `RuntimeError`; if `phenix.molprobity` / `clashscore` fails, a
  `WARNING:` is written to `stderr` and `CLASH` scores with 0 probe clashes.
- `score_models(pdbs, cifs=(), **opts)` — scores multiple PDB files in one warm Python process, importing `mmtbx`/rotamer/Rama
  tables and parsing ligand `.cif` files once (honors `overridefile=` / `override*=` and `cdl_interp=0|1`).
- `ModelScorer(pdb, cifs=(), **opts)` — builds `mmtbx.model` + geometry restraints + CDL proxies once for a fixed topology;
  `score_sites(sites_cart=None, include_clashes=True, fullgeo=None, clashes=None, cbdevlog=None, outprefix=None, **override_opts)`
  updates coordinates, riding H (`idealize_h_riding`), and CDL targets in memory (`~3.7 s` with Probe clashes, `~1.6 s` with
  `include_clashes=False`, `~5.0 s` when also writing `outprefix=` files).
- `score_files(pdb, geo, rama, rota, cbdev, coot=None, **opts)` — scores precomputed Phenix files with zero external calls
  (`read_occupancies(pdb)` also skips `XP` records directly).
- `score_items(items, averages, clashes=(), nb_phys=0.0, opts=None)` — computes the v2 sum from `{category: [E_1, ...]}` (or
  weighted `[(E_1, w_1), ...]`, and optional `(seq, N_override)` tuple) and `{name: (mean, n)}` (average keys are
  case-insensitive, so both `'clash'` and `'CLASH'` apply the `+ n` clash offset).
- Returned dictionary (`r`) and `json=` schema:
  - `r['wE']`: `float` (`g6`-rounded when `round=1`, full `float64` when `round=0`).
  - `r['terms']`: `{category: {'outliers': float|None, 'n_gt_001': int|None, 'N': int|float|None, 'average': float}}`.
  - `r['items']`: `[(weighted_val, category, k, N, Pnn, energy), ...]` sorted descending (`k` = 1-based energy rank within
    `category`, matching column 3 of `<prefix>_v2items.txt`; omitted from `json=` for size, written by `items=FILE`).
  - `r['weighted']`: `[(weighted_val, 'avg_<name>' | 'clash' | 'nb_occ_phys'), ...]`.
  - `r['nb_phys']`: `(sum_soft_repulsive_lj, n_repulsive_contacts)`; `r['nb_occ_phys']`: occupancy-weighted sum
    `Σ min(occ_a, occ_b)·soft(LJ⁺)`.
  - `r['nonbond']`: `{'N': ..., 'total_occupancy': ..., 'nb_occ_phys': ...}` (in `occ`/`bonds` modes), `r['n_clashes']`: `int`,
    `r['options']`: normalized options dict.

### Counter-fit files and overrides

Ports of counter-fit's factory scorer `code_v2/molprobify_runme.com` (md5 `457d87ea` = `molprobify_v2.com` + `cdl=`,
`cdl_interp=`, and `symop=` in fullgeo), for its `fudgeify.py`. All of these work in-process under `backend=mmtbx` (the default
under `phenix.python`, **~6.7 s warm / ~8.0 s cold on 1 CPU**, vs 24 s on 5 CPUs via CLI) as well as under `backend=cli`.

- `overridefile=FILE` (also any `override*=` key on both the CLI and Python API, as in the tcsh): lines
  `KEY OVERRIDE ideal sigma | name_resnum ...`, e.g. `TORSION OVERRIDE -100 15 | N_12 CA_12 CB_12 SG_12`. A restraint whose key
  and atoms (name_resnum, so every altloc) match gets the lowest energy its overrides allow; this changes wE (including in
  batch `score_models` and `ModelScorer`). A TORSION override also drops that residue's RAMA (backbone atoms only), ROTA (any
  side-chain atom) or OMEGA (CA…CA) items. A missing file is ignored, as in the tcsh.
- `cdl_interp=0|1`: when `1`, interpolates CDL backbone bond/angle ideals between `phi`/`psi` bins (`interpolate=True` in
  `mmtbx.conformation_dependent_library.update_restraints`, matching `cdl_interp.py`); `0` (default) uses standard CDL bins.
- `fullgeo=FILE`: `<prefix>_fullgeo.txt` as the tcsh writes it with `keepgeo=1`: `key energy delta obs ideal sigma | atom alt
  resname chain resnum - ...`, H kept, ` symop=<op>` on symmetry-mate contacts and bonds, after overrides, ordered in pure
  ASCII byte order without mutating process locale (matches the tcsh `sort -k2gr` run in the C locale).
- `clashes=FILE`: `<prefix>_clashes.txt` (`CLASH ljenergy -overlap |atom16|atom16`, from a `flip_symmetric_amino_acids=True`
  hierarchy). `cbdevlog=FILE`: `<prefix>_cbetadev.log` in exact `phenix.cbetadev` format (model basename in column 1, no stderr
  banner in either `mmtbx` or `cli` mode). `outprefix=P`: all three, as `P_fullgeo.txt`, `P_clashes.txt`, `P_cbetadev.log`.
- Python: the same keywords on `score_model`, `ModelScorer.score_sites`, and `score_files`, or
  `write_counterfit_files(geo, coot, cbdev, overridefile, fullgeo=, clashes=, cbdevlog=, outprefix=)` on its own.
- `clashsplit=0|1` (`mmtbx` backend): when `1`, runs `clashscore` (`reduce` + `probe`) once per altloc letter on that letter's
  atoms plus blank-altloc atoms and merges the clashes (deduplicating blank–blank pairs by worst overlap), avoiding `reduce`
  H-placement fallbacks on 3+ alternates.
- `idealeff=FILE` (`mmtbx` backend, requires `cdl=False`): applies `geometry_restraints.edits` from a Phenix `.eff` file (e.g.
  AIMNet2 targets) before scoring. `drop=CATS`: comma-separated list of categories (`BOND`, `ANGLE`, ..., `CLASH`) omitted from
  `wE` while still writing the counter-fit output files.
- Factory call equivalent to `molprobify_runme.com MODEL.pdb keepgeo=1 cdl=True cdl_interp=0 overridefile=overrides.txt`
  (runs in-process on 1 CPU in ~6.7–8.0 s, or pass `cdl_interp=1 clashsplit=1` for `ground_factory`):
  `phenix.python wE_v2.py MODEL.pdb cdl=True overridefile=overrides.txt outprefix=MODEL`.

### Presets and stabilization options (`v20=1`, `stable=1`, factory / trajectory mode)

In Oct–Nov 2026 `v2.0` (`v20=1`: `pnn=exact, occw=0, nbN=occ`), the largest of `N` pure-noise deviates landed right where
`Pnn(z, N) ≈ 0.5` (the steepest slope of `Pnn`, `NUMBERS.md` `[N:v2-stability]`), producing ~9× larger seed scatter
(`sd ≈ 0.59–0.70`) and 3-decimal PDB round-off jitter (`sd ≈ 0.55`, span `1.81`) than v1 while unweighted conformer sums
inflated `wE` with altloc count `K`. Since 6 Dec 2026 (Patches 12–14), **default `wE_v2`** enables `occw=1`, `nbN=bonds`
(`nbratio=3.5`), and polynomial-free `pnn=blend` (`p0=0.0027`), making `K`-conformer splits strictly score-invariant out of the
box and cutting `1aho` seed scatter ~5× (`sd ≈ 0.11–0.17`) without fitted polynomial constants. Additional presets and opt-in
keywords control legacy parity and smooth trajectory scoring:

- `v20=0|1` (alias `legacy=0|1`): preset setting `pnn=exact, occw=0, nbN=occ` (and legacy `softPnna` on Probe `CLASH`),
  reproducing Oct–Nov 2026 `wE_v2` numbers digit-for-digit (`wE0 best` `54.2861`, `wE0 lotswrong` `836.406`).
- `occw=1|0` (default `1`): weights every category's outlier contributions *outside* `Pnn` (`w · w_out(√E, N_eff) · soft(E)`
  with `N_eff = Σ w`, avoiding `nboutw=1`'s partial-occupancy clash hiding) and weights category means by `w = min_atom(occ)`.
  Splitting a conformer into `K` identical copies of occupancy `1/K` is strictly score-invariant across all 10
  `mmtbx`/MolProbity categories (`16.224752` across `K ∈ {1, 2, 4, 5, 10}` on `onechain.pdb` conformer A, `239.380601` across
  `K ∈ {1, 2, 5}` on `1AHO.pdb` at `round=0`).
- `nscale=1.0` (`float > 0`): multiplies each category's effective `N` inside `Pnn(z, nscale·N)` (leaving `chisq` average degrees
  of freedom unchanged). At `nscale=10` (used in `stable=1`), noise maxima sit in the flat tail of `Pnn`.
- `clashmode=probe|smooth|none`: `probe` (default) uses v1/v2's `1 + n·worst` formula; `smooth` subtracts Probe's `-0.400 Å`
  threshold energy `lj(2.6, 3)` (`C^0`-continuous onset `0.000000` across `-0.400 Å` instead of `0 → 2.9308`) and scores each
  clash individually with `Pnn(z, nscale·N_nb)` (suppressing `[N:balanced-ens]`'s spurious `N = 6..12` Probe/Reduce switching);
  `none` omits the Probe `CLASH` term (and skips running `clashscore` in `mmtbx` unless `clashes=`/`outprefix=` is requested,
  halving `score_model` time to `~2.7 s`).
- `nbphysw=0.0` (`float >= 0`): adds `nbphysw · nb_occ_phys` (`nb_occ_phys = Σ min(occ_a, occ_b)·soft(LJ⁺)`) so mild packing
  bumps (`LJ < 3`: `s15_rw`, `blk_rw`, `RoPE`, `Accepted2`, `island`) separate cleanly without inflating conformer splits.
- `cbmode=lovell|cdl`: `lovell` (default) uses `phenix.cbetadev` fixed targets; `cdl` constructs `CB_ideal` analytically from
  each conformer's own `.geo`/`mmtbx` `CA–CB` bond and `N–CA–C`, `C–CA–CB`, `N–CA–CB` angle ideals (works in `mmtbx`, `cli`, and
  stdlib `score_files`, and writes CDL `_cbetadev.log` when `cbdevlog=`/`outprefix=` is set). Note: keep `cbmode=lovell` when
  comparing unrefined over-parameterized ensembles such as 10-conformer `cacbtb.pdb`, whose CDL residuals are artificially small.
- `stable=0|1`: convenience preset setting `round=0, cdl_interp=1, nscale=10, clashmode=smooth, occw=1, nbphysw=0.1, pnn=exact,
  nbN=occ, ridingh=1` (any explicit `key=value` overrides individual preset keys; `v20=1` also sets `ridingh=1`). Each mode defines its own scale (`wE0 best`: default
  `12.35`, `stable=1` `10.96`, `v20=1` `54.29`); never mix numbers across modes.

| metric / model test (`1aho`, 364 models of `[N:v2-stability]`) | `v20=1` (Oct–Nov 2026) | default (`pnn=blend`, `occw=1`, `nbN=bonds`) | `stable=1` |
|---|---|---|---|
| `best_wE0` (9 seeds, mean ± sd) | 53.22 ± 0.592 | **12.17 ± 0.101** (`blend_poly`: `13.26 ± 0.115`) | **10.85 ± 0.067** |
| `bestH1` (16 seeds, mean ± sd) | 53.01 ± 0.701 | **12.17 ± 0.147** (`blend_poly`: `± 0.167`) | **10.88 ± 0.105** |
| 16 relabel / model arms with `t < -2` vs control | 2 (`Thr57 −5.1`, `cac_best −6.8`) | **none (`0 / 16`)** | **none (`0 / 16`)** |
| 20 `wE0_dist` rows with 9-seed mean below `best` | 3 (`cac_otw39`, `cac_best`, `cac_otw1`) | 2 ties (`cac_otw39 −0.06`, `cac_best −0.02`; best sd 0.10) | **none** |
| `K`-conformer split invariance (`K = 1..10`, `round=0`) | fails (`41.35 → 27.16`) | **exact to `< 10^-9`** | **exact to `< 10^-9`** |
| `cf9` (`best` / `rope` / `cacbtb` / `fused` / `otw39` / `lotswrong`) | 54.29 / 54.78 / 61.58 / 110.96 / 219.60 / 836.41 | **12.35 / 12.45 / 14.11 / 34.95 / 83.23 / 377.58** | **10.96 / 11.22 / 13.23 / 27.98 / 72.48 / 290.45** |

## The formula

Every term is an energy on the scale of a squared Gaussian deviate, E = z². Two weights turn energies into wE:

- **Outlier weight** (default `pnn=blend`, `p0=0.0027`, polynomial-free):
  `w_blend(z, N, p0) = Pnn(z, N_g) · Φ(|z| − z_50(N_g))`, where `Pnn(z, N) = erf(|z|/√2)^N`,
  `N_g = max(N, ln(2)/(−ln(1 − p0)))` (`256.37` at singleton two-sided `p0 = 0.0027`; `p0 = 1` disables the singleton floor),
  `z_50(N_g) = √2·inverf(0.5^(1/N_g))`, and `Φ(x) = 0.5·erfc(−x/√2)`. Pass `pnn=exact` (`v20=1`) for pure `Pnn(z, N)`, or
  legacy `pnn=soft` / `pnn=blend_poly` (`soft3`) for v1's polynomial `softPnna`. Every item is weighted outside `Pnn` by
  conformer occupancy `w = min_atom(occ)` (`occw=1` default; `occw=0` unweighted).
- **Average weight** (chi-square): chisq(x, k) = P(χ²_k < x) = igamma(k/2, x/2) for k < 3200, else erf(√x − √k)/2 + 0.5.
  For a category with mean energy m over n items, x = n·m: ≈ 0 when m ≈ 1 or less, → 1 when the whole category is too wide.
- **Softening:** soft(E) = E for E ≤ 10, else 10 + ln(E/10). Applied to every outlier and every average.

```
wE = Σ_categories Σ_items(E_i > 0)  w_i · w_blend(√min(E_i,400), N_c, p0) · soft(E_i)   (outliers)
   + Σ_averages  chisq(n·clip(m,0,400), n) · soft(max(m,0))                              (as v1; occ-weighted m, n)
   + clash term                                                                          (worst×count, Φ weight)
   [+ NB_PHYS if nbmode = physical or both; + nbphysw · nb_occ_phys if nbphysw > 0]
```

Here `w_i = min_atom(occ)` (`occw=1` default; `w_i = 1` when `occw=0`) and `N_c = Σ_i w_i` over all items in the category, zeros
included (for `NONBOND` at default `nbN=bonds`, `N_c = nbratio · Σ w(BOND_all)`). v1 applied `softPnna` to the single worst item
of each category; v2 aggregates every item so each real outlier pays while the singleton floor (`p0 = 0.0027`, `N_g ≥ 256.37`)
and Gaussian shoulder `Φ(|z| − z_50(N_g))` prevent normal `< 3σ` thermal scatter from piling up.

### Categories and their energies

| category | items (source) | energy E |
|---|---|---|
| BOND | every bond restraint of `phenix.geometry_minimization macro_cycles=0` .geo, no H atoms | .geo residual, (Δ/σ)² |
| ANGLE | every angle restraint, no H | .geo residual |
| TORSION | every dihedral restraint, no H | .geo residual |
| CHIR | every chirality restraint, no H | .geo residual |
| PLANE | every atom of every plane restraint (one item per atom), no H | (δ/σ)² of that atom |
| OMEGA | every CA–C–N–CA dihedral of the .geo | [(sin ω / sin 4.014°)² + (1 + cos ω)^10] / (2·nPro + 1), nPro = prolines at residue number ±1 |
| RAMA | every residue line of `phenix.ramalyze`, any chain (chain A only before 24 Nov 2026; patch note 10) | z² with p = score%/100 = erfc(z/√2), i.e. 2·inverf(1 − p)²; 99 if p rounds to 0 |
| ROTA | every line of `phenix.rotalyze` with occupancy > 0 | same as RAMA |
| CBDEV | every line of `phenix.cbetadev` | x = dev/0.032 Å is a chi(3) deviate; E = Gaussian z² with the same two-sided tail: P = erfc(x/√2) + √(2/π)·x·e^(−x²/2), E = invnorm(P/2)² (E = x² for x > 37) |
| NONBOND | see below | LJ in well depths |

"No H" means: an item that involves any atom whose name starts with H is dropped (non-bonds keep their H). The .geo comes from
`phenix.geometry_minimization model.pdb macro_cycles=0 stop_for_unknowns=false allow_polymer_cross_special_position=True
const_shrink_donor_acceptor=0.6`.

### Non-bonds (default `nbmode=occ`, `nbN=bonds`, `nbratio=3.5`)

- Each .geo non-bonded pair with model distance r and phenix vdW distance r0 gets
  LJ = lj0(r, r0) − lj0(6, r0), lj0(r, r0) = 4[(s/r)^12 − (s/r)^6], s = r0·2^(−1/6).
  This puts the LJ minimum (−1) at r0 and the zero crossing at 0.89·r0. Repulsive contacts are those with LJ > 0.
- H–H contacts between two ARG residues are dropped (`ignore=ARGH`).
- **Outlier items:** every repulsive contact's LJ, weighted outside `Pnn` by `w = min(occ_a, occ_b)` (`occw=1` default),
  evaluated against fixed `N = nbratio · Σ w(BOND_all)` (`nbN=bonds`, default `nbratio=3.5` first-shell `< 1.2·r0` contacts per
  covalent bond across all filtered `.geo` bonds including `X–H`; conformer-split, water-count, and H-presence/united-atom
  invariant, even when repulsive contacts outnumber `N`; Patch 12–13). `N` never counts repulsive contacts, which was v1's
  NONBOND-n flaw (an extra bump lowered wE).
- **Average term:** m = Σ w·LJ⁺ / N, w = min(occ_a, occ_b), with the usual chi-square weight (≈ 0 for every model tested:
  m ≈ 0.01–0.06).
- **NB_PHYS** = Σ soft(LJ⁺) over all contacts is printed, but enters wE only with `nbmode=physical` or `both`.
- Other modes: `nbN=occ` (`v20=1`; `N = round(total atom occupancy of the model, waters and H included)`);
  `nbmode=bonds` (N = number of non-H bonds; average = Σ LJ⁺ / N_bonds); `stat` (every contact an item, N = all
  contacts, E = invnorm(P0·e^(−k·LJ)/2)² for LJ > 0 with P0 = 1.045e-3, k = 0.667); `nbN=vdw120|vdw100` (N = occupancy-
  weighted number of contacts within 1.2 / 1.0 × r0); `nboutw=1` (outlier items w·LJ).

### Averages and the clash term

- Averages: BOND, ANGLE, TORSION, CHIR, PLANE, OMEGA, RAMA, ROTA, CBDEV (occupancy-weighted mean of the same item energies when
  `occw=1`, unweighted mean when `occw=0`), NONBOND (above), CLASH.
- Clashes: probe clashes from `phenix.molprobity ... output.coot=True` (`molprobity_coot.py`); each with overlap d gets
  E = LJ(3 + d, 3). With n clashes and worst E_w:
  clash term = Φ(√min(1 + n·E_w, 400) − z_50(n)) · (soft(1 + n·E_w) + n) in polynomial-free default mode (or legacy
  softPnna(√min(1 + n·E_w, 400), n) · (soft(1 + n·E_w) + n) when `v20=1` or `pnn=soft|blend_poly`), and the CLASH average adds
  chisq(n·clip(m,0,400), n) · (soft(m) + n). Legacy `softPnna` is v1's polynomial approximation:
  1 − 2^(−(|z|/a(N))^e(z,N)), a = −0.0192266·L² + 0.751694·L + 1.12482, e = 0.736621·L + 0.21805·z + 1, L = log10 N.
  Clash-free models have no clash term.

### Constants and their origin (NUMBERS `[N:wE-v2]`)

- cbsigma 0.032 Å per component: rms/√3 of 57,000 Cβ deviations in 500 truth re-refinements.
- Rama/rota: z² with the two-sided relation (v1 used inverf(1 − p)² = z²/2).
- Omega σ 4.014°, softening at 10, cap 400 for the weights: as v1.

### Rounding

The tcsh scorer passes numbers between awk and gnuplot as text, so most intermediate values are rounded to 6 significant digits
(gnuplot prints 15). `wE_v2.py` copies this by default (`round=1`) so its wE matches the tcsh output digit for digit; pass
`round=0` (`round_numbers=False`) to disable intermediate rounding and the `%g == 1` Rama/Rota 99-cap. If you implement the
formula in your own code without that rounding, expect differences in the last printed digit only.

## Behaviour you should know about

- **Near the truth, v2 is mostly terms that correct models pay too.** Under the default (`pnn=blend`, `p0=0.0027`, `occw=1`,
  `nbN=bonds`), `wE0 best.pdb` scores **12.35** (`RAMA` 3.93, `ROTA` 3.31, `CBDEV + OMEGA` 3.63, `TORSION` 1.47, `NONBOND` 0),
  whereas `v20=1` gives **54.29**, `stable=1` gives **10.96**, and Challenge v1 gives **≈ 18** for the same models — never
  compare numbers across v1, default v2, `v20=1`, and `stable=1`.
- **Seed scatter near the truth:** under the 6 Dec default (`pnn=blend`, `p0=0.0027`), seed scatter on `best_wE0` is
  **sd 0.101** (`best_H1`: `sd 0.147`; SLURM 33440464, `NUMBERS.md` `[N:v2-default-dec06]`), comparable to Challenge v1
  (`0.05–0.11`) and `stable=1` (`0.07–0.11`). On 1aho the singleton floor does most of this: with `p0=1` the sd is 0.21–0.27.
  The near-truth ranking also depends on `cbsigma`: of 0.026–0.040 Å it held only at 0.032 (`[N:v2-default-dec06]`). Under legacy
  `v20=1` (`pnn=exact, occw=0`), seed scatter is much larger (**sd 0.36–0.70**, `[N:v2-stability]`) because refined correct
  models' largest Cβ deviations (`0.115–0.122 Å`) sit on the steep wall of unweighted `Pnn(z, N)` at `σ = 0.032 Å`. Even with
  low scatter, compare nearby basins across several refinement seeds rather than one.
- **The LJ distance is v1's:** the well minimum sits at phenix's r0 (the onset of phenix's repulsion), so the zero crossing is
  0.3–0.4 Å short and overlaps up to ≈ 0.3 Å score as attractive (`[N:ser40-ljfix]`). With the minimum moved to 1.12·r0
  (σ = r0), the geometry-fixed Glu32 C···HG2 pair (2.36 Å vs r0 2.92) scores LJ 36 in every model and saturates NONBOND; such
  pairs would need excluding first. There is no attraction, electrostatics or hydrogen-bond term.
- **Mild extra bumps are invisible in the default mode:** contacts with LJ < 3 get Pnn ≈ 0. Only NB_PHYS (an aggregate) sees
  them. For example, the RoPE layout costs +3.25 ± 0.03 in the physical non-bond sum against best_H1's layout (worse in 32/32
  seeds), but wE v2 only +0.25 ± 0.16, which is not significant (`[N:wE-v2]`).
- **H are scored as provided (since 9 Dec, `ridingh=0`).** H never enter BOND/ANGLE/TORSION/CHIR or their own PLANE items,
  but heavy-atom PLANE items are deviations from a plane fitted through the H too, NONBOND includes contacts to H, and
  `nbN=bonds` counts X–H bonds (CLASH is unaffected: reduce rebuilds every H). Before 9 Dec both scorers re-placed every H
  at its riding position first (phenix.geometry_minimization's default `minimization.riding_h=True`; `ridingh=1`, and the
  `v20=1` / `stable=1` presets, keep that). Riding placement uses the restraint ideals, so edited ideals (`idealeff=`) also
  moved H: AIMNet2 ideals pushed amide H 0.27–0.35 Å out of plane and added +53 / +59 PLANE on 7KR0 / 7R2H (patch note 15).
  Models whose own H carry nuclear X–H lengths (Amber, AQuaRef: ≈ 1.09 Å vs phenix's X-ray 0.97 / 0.86 Å) put H closer to
  their neighbours than X-ray-refined models do; that case is not tested.
- **The phenix version is part of the score.** The geometry energies are phenix's restraint residuals (its library, CDL, and
  vdW distances), so hold one phenix version fixed within a comparison. Both the tcsh scorer and `wE_v2.py` use whatever phenix
  is on PATH (on octamus1 that is 2.1rc2-6037), and both pass `const_shrink_donor_acceptor=0.6`.
- **Quirks kept from the scorer** (reproduced, not fixed): omega's proline neighbour test uses residue numbers and ignores
  the chain; the CLASH terms add n to the energy before weighting; the probe CLASH term double-counts contacts that NONBOND
  also charges (JH's decision, 22 Oct). RAMA read chain A only until 24 Nov 2026; it now reads every chain (patch note 10).

## Validation

**6 Dec 2026 default (`pnn=blend`, `p0=0.0027`, `occw=1`, `nbN=bonds`, `nbratio=3.5`) vs `v20=1`:** on octamus1 (phenix
2.1rc2-6037, gnuplot 4.6, phenix.python 3.9; SLURM 33438346 and precomputed `.geo`/MolProbity outputs from SLURM 624678),
`molprobify_v2.com`, `wE_v2.py` on the same files (`score_files`), and `wE_v2.py` end-to-end (`score_model` in-process `mmtbx`)
agree to every printed digit across both clash-free (`wE0 best`: `12.3480` default / `13.4630` `pnn=blend_poly` / `54.2861`
`v20=1`) and clashing (`wE0 lotswrong`: `377.581` default / `836.406` `v20=1`) models:

| model | default `wE_v2` (6 Dec) | `v20=1` (`tcsh` = `score_files` = `mmtbx`, SLURM 624678) |
|---|---:|---:|
| wE0 best | **12.348** (`tcsh` = `files` = `mmtbx`) | 54.2861 |
| best_H1 seed 2001 | **11.8062** | 51.4465 |
| wE0 rope | **12.4523** | 54.776 |
| cacbtb.pdb (as provided) | **14.106** | 61.5809 |
| wE0 fused | **34.9453** | 110.959 |
| otw39 as distributed | **83.2264** | 219.603 |
| wE0 qfit_best (clashes) | **127.874** | 300.745 |
| wE0 af2_combo24 (clashes) | **290.876** | 599.508 |
| wE0 lotswrong (clashes) | **377.581** (`tcsh` = `files` = `mmtbx`) | 836.406 |

Legacy `v20=1` single-option checks on `wE0 lotswrong` (SLURM 624678, `tcsh` = `wE_v2.py` on the same files): `v20=1` 836.406;
`v20=1 nbmode=bonds` 836.266; `v20=1 nbmode=stat` 879.298; `v20=1 nbmode=physical` 916.068; `v20=1 nbmode=both` 1001.92;
`v20=1 nbN=vdw120` 831.663; `v20=1 nboutw=1` 825.152; `v20=1 pnn=soft` 1178.44; `v20=1 cbdof=2` 890.951.

In all 17 runs, the item list (`items=`, the analogue of the tcsh `<prefix>_v2items.txt`) matched the tcsh list across all six
columns (`weighted_val`, `category`, within-category rank `k`, `N`, `Pnn`, `energy` to 6 digits; in `pnn=soft`, 12 bottom-of-list
items around `10^-15`–`10^-20` differ by 1 ULP in `1 − 2^v` cancellation between C `pow` and Python `**`, with zero effect on
any category sum or `wE`), and so did every per-category term. Additional checks on octamus1 (SLURM 624798, 624958):
- `7KR0` under Phenix 2.2-6143 (`mac077`: `34.4368`, including all-underflow `NONBOND - - - 0.0000`; `mac095`: `183.011`) matched
  `molprobify_v2.com` across `wE`, `_v2terms.txt`, and all 6 columns of `_v2items.txt`.
- `wE0 lotswrong` + 200 Amber `XP` extra-point lines scored `836.406` (`NONBOND` `N = 1016`) end to end, matching
  `molprobify_v2.com` and creating its temporary workspace in `/dev/shm/$USER` when `TMPDIR` was unset.
- `wE0 best` with `round=0` (`round_numbers=False`) gave `54.2860604`; `cdl=False` gave `54.2861` (`NB_PHYS` `20.6244` vs
  `21.0973` with CDL on).

Matching the list needs one more gnuplot quirk: an item whose Pnn underflows to exactly 0 is dropped from the list (gnuplot
prints an error instead of a value); its value would be 0 anyway, so wE is unaffected.

## Files

- `wE_v2.py`: the scorer (this directory, md5 `7d1ee1c5`; initial unpatched copy in `history/erudition_wE_v2/wE_v2.py`, md5 `43cc9b65`).
- `README.md`: index of this directory; `studies/`: scripts and small results of the tests behind these notes (24 Nov – 9 Dec).
- `../erudition/molprobify_v2.com` (`../molprobify_v2.csh`): copy of the tcsh source of truth (md5 `c22fbbe7`; `f0e8da1d` / `9ac4d200` / `7f4b6fdf` / `ae036bcb` / `e247bc5f` / `fe6e46ab` / `c461987c` before).
- Tests on octamus1:
  - `/scratch/jamesh/erudition_wEv2py_2026-11-15/` (initial 17-run validation, SLURM 624678).
  - `/scratch/jamesh/agy_wEv2_check_2026-11-15/` (`7KR0` Phenix 2.2-6143, Amber `XP`, `/dev/shm`, `round=0`, `cdl=False`, and
    19-run 6-column `items=` regression check; SLURM 624798, 624958).
  - `/scratch/jamesh/erudition_wEv2py_2026-11-15/cf/` (counter-fit files and overrides vs code_v2; `cfrun.sh`, `cmp_cf.sh`,
    `check2.sh`; SLURM 625274, 625293).
  - `/scratch/jamesh/agy_wEv2_check_2026-11-15/cf_inproc/` (18 end-to-end in-process `backend=mmtbx` counter-fit reference runs,
    `cdl_interp=1` reference + `mmtbx`/`cli` checks, and `score_models`/`ModelScorer` override checks; SLURM 627890).
  - `/scratch/jamesh/agy_wEv2_stability_2026-11-17/` (364-model `[N:v2-stability]` cross-check + 164-model seed-scatter & relabel
    tables, `K`-split conformer invariance, `-0.400 Å` Probe continuity, `b5k1B` `N=1..20` ensembles, and sub-mÅ coordinate
    round-off jitter; SLURM 634794, 635015, 636319, 636681).
  - `/scratch/jamesh/wEv2_git_2026-11-24/` (blank-chain / 4-digit resnum `RAMA_LINE` + `RAMA_OVERRIDE_MODULO = 9999` Mac1
    parity check; SLURM 31115245).
  - `/scratch/jamesh/wEv2_nbratio_2026-12-05/`, `/scratch/jamesh/wEv2_nbratio_2026-12-06/`, and
    `/scratch/jamesh/wEv2_defaults_2026-12-06/` (empirical nonbond-to-bond ratios across 8 crystal folds, `nbN=bonds` +
    `nbratio=3.5` + `NONBOND` `Nthings` overflow fix parity, default `occw=1` + `nbN=bonds` + polynomial-free `pnn=blend`
    (`p0=0.0027`) parity, `K`-split conformer invariance, 364-model benchmarks, and `counter-fit` staging; SLURM 33400550,
    33400851, 33401095, 33415304, 33415646, 33428026, 33438346).

## Patch notes (15 Nov – 9 Dec 2026)

Changes applied to `wE_v2/` over the initial port (`43cc9b65`):
1. **Linux `/dev/shm/$USER` default temp dir (`_mkdtemp`):** avoids writing `.geo` and Phenix logs to node-local `/tmp` on
   `octamus1` when `workdir` and `TMPDIR` are unset.
2. **Amber `XP` extra-point handling:** `score_model()` no longer overwrites `f['pdb']` (`this.pdb`, `XP`-stripped) with the
   unstripped input path, and `read_occupancies()` also skips `XP` records directly for `score_files()`.
3. **Within-category rank `k` in `score_items()`:** category energies are sorted descending before `enumerate(..., 1)` so `k` in
   `r['items']` and `items=` matches `<prefix>_v2items.txt` (`1` = worst item in category).
4. **Residue `0` / negative residue numbers in `OMEGA`:** replaced Python floor modulo `% 9999` with `math.fmod(..., 9999)` to
   match `awk` remainder for N-terminal `<= 0` residue numbers adjacent to proline.
5. **Validation, safety, and precision options:** added `cdl=True|False` and `round=1|0` (`round_numbers=True|False`), Maclaurin
   `inverf(y)` series for `|y| < 10^-5`, strict option/CLI validation, `shutil.which` executable resolution (supporting Windows
   `.bat` wrappers), stale-output cleanup on `workdir=` reuse, non-zero exit checks (`RuntimeError` on required steps, `stderr`
   warning if `phenix.molprobity` omits `molprobity_coot.py`), and case-insensitive `'clash'`/`'CLASH'` handling in
   `score_items()`.
6. **Performance (`backend=mmtbx`, `ModelScorer`, batch CLI, fast `.geo` parser; SLURM 625267, 625273, 625283):**
   - **In-process `mmtbx` (`backend=auto|mmtbx`):** **6.8 s** cold / **5.5 s** warm on `1aho` (`3.9 s` on `fused`; all 9 `1aho`
     models in **~50 s** vs **~322 s** via subprocesses, **6.5–9.2× faster**), reproducing `molprobify_v2.com` to the printed
     digit across all 9 `1aho` models, all 8 `lotswrong` options, Amber `XP`, and `7KR0` (`mac077` / `mac095` under Phenix 2.2).
     With `round=0` under `mmtbx`, unquantized C++ float64 residuals/distances/scores are used directly (`53.99650357` on
     `wE0 best` vs `54.2860604` from 3-digit `.geo` text).
   - **`ModelScorer.score_sites()`:** **3.7 s**/call with Probe clashes (**9.6×**), **1.6 s**/call with `include_clashes=False`
     (**22×**) after one `1.7–2.7 s` topology build.
   - **Parallel CLI (`backend=cli jobs=3`):** **18.3 s** vs **35.8 s** serial (**1.95×**).
   - **Fast `parse_geo()` / `score_files()`:** **0.38 s** vs **0.95 s** on `wE0 best` (**2.5×**; `1.04 s` on 4,298-atom `mac077`).
7. **Counter-fit files and overrides (erudition, 15 Nov; merged onto `c7b323c9`):** `overridefile=`, `fullgeo=`, `clashes=`,
   `cbdevlog=`, `outprefix=`. Against code_v2 (`keepgeo=1 debug=1 cdl=True cdl_interp=0`, phenix 2.2-6143) on the 9 `1aho`
   models, without and with counter-fit's 1aho overrides (Cys12 chi1, Gln32/Gln37 chi3), all 18 runs gave the same wE (e.g.
   `wE0 best` 54.2861 / 42.8183) and byte-identical fullgeo, clashes, cbetadev log and items files; each fullgeo carried
   4,007–4,031 `symop=` lines and 5 overridden lines.
8. **In-process counter-fit files, `cdl_interp=1`, and merge fixes (16 Nov; SLURM 627890):**
   - Fixed `score_models()` / `ModelScorer` / multi-PDB batch CLI ignoring `overridefile=` (and rejected single-model file
     options `fullgeo=`, `clashes=`, `cbdevlog=`, `outprefix=` in multi-PDB CLI batch mode); accepted `override*=` keys in the
     Python API as well as the CLI; changed `_sort_k2gr()` to pure C-locale ASCII byte comparison without mutating global
     `LC_COLLATE`.
   - Enabled in-process `backend=mmtbx` (and `ModelScorer.score_sites`) for `overridefile=`, `fullgeo=` (`model.restraints_as_geo()`),
     `clashes=` (`cl_res.as_coot_data()`), `cbdevlog=` (`cb_res.show_old_output(..., prefix=stem)`), and `outprefix=`, and
     cleaned up `backend=cli` `cbetadev.log` (real PDB stem in column 1, `stderr` banner kept separate) so both backends write
     byte-identical files.
   - Ported `cdl_interp=0|1` in both `backend=mmtbx` (`_cdl_interp_context` injecting `interpolate=True` into
     `mmtbx.conformation_dependent_library.update_restraints`) and `backend=cli`.
   - Verified end-to-end in-process (`backend=mmtbx`, Phenix 2.2-6143) across all **18** `code_v2` reference runs (`9` `1aho`
     models × `{noovr, ovr}`): exact `wE` match and **byte-identical** `_fullgeo.txt`, `_clashes.txt`, `_cbetadev.log`, and
     `_v2items.txt` (`0` diffs across all 18 runs; **~6.7 s** warm / **~8.0 s** cold on **1 CPU**, `5.0 s` via `ModelScorer`
     with `outprefix=`, vs `24 s` on 5 CPUs via CLI). Verified `cdl_interp=1` against two `code_v2` + `cdl_interp.py` reference
     runs (`wE0_best` + overrides `42.8183`, `wE0_lotswrong` `857.206` vs `836.406` at `cdl_interp=0`), matching `wE` and all
     four output files byte-for-byte in both `backend=mmtbx` and `backend=cli`.
9. **Stabilization options (`nscale=`, `occw=`, `clashmode=`, `nbphysw=`, `cbmode=`, `stable=1`; 17–18 Nov, SLURM 634794, 635015, 636319, 636681):**
   - Added opt-in keywords `nscale=1.0`, `occw=0|1`, `clashmode=probe|smooth|none`, `nbphysw=0.0`, `cbmode=lovell|cdl`, and
     `stable=0|1` (`STABLE_PRESET`: `round=0, cdl_interp=1, nscale=10, clashmode=smooth, occw=1, nbphysw=0.1`) across
     `score_model`, `score_models`, `ModelScorer`, `score_files`, and `score_items`, keeping all default behavior unchanged
     (`364 / 364` exact match to `[N:v2-stability]` SLURM 633923).
   - Verified `mmtbx` vs `cli` `score_files` parity, exact `K`-conformer splitting invariance (`41.345952` across
     `K ∈ {1, 2, 4, 5, 10}`), `C^0` onset across Probe's `-0.400 Å` boundary, monotonic `b5k1B_n01..n20` ensemble scaling
     (`88.74 → 176.85` vs default v2 `226.17 → 2848.46`), **7.6×** lower sub-mÅ PDB round-off jitter (`sd = 0.072` vs `0.550`),
     and **8.8×** lower seed scatter (`best_wE0` `10.85 ± 0.067` vs `53.22 ± 0.592`) across all 364 models of `[N:v2-stability]`
     with **0 / 20** `wE0_dist` rows below `best` and **0 / 16** negative relabel arms.
10. **RAMA from every chain (24 Nov; JH "fix the chain-A-only bug"):** v1 and v2 kept only `phenix.ramalyze` lines starting
    with chain ` A` (`/^ A/`), so protein in any other chain had no Ramachandran items. Now every residue line counts:
    `RAMA_LINE = /^[ A-Za-z0-9][A-Za-z0-9] +-?[0-9]/` in `parse_rama` and the in-process path of `wE_v2.py` (md5 `69f3f4fa`;
    `241f26b5` before), the same regex in the tcsh `molprobify_v2.com` (`fe6e46ab`) and v1 `molprobify_runme.com`
    (`9397c563`). Models with all protein in chain A score exactly as before: best, `cacbtb.pdb`, lotswrong and counter-fit's
    2-conformer truth gave the same `wE` to every printed digit, tcsh and Python, default and `stable=1` (SLURM 31094541,
    31094548; octamus1 `/scratch/jamesh/erudition_chainA_2026-11-24/`). The Challenge truth `fmodelme.pdb` (conformer B as
    chain B) went from `24.6464` to `39.5085` (`stable=1`: `8.4895` → `10.0485`): RAMA `6.09` → `20.79`, N `62` → `124`,
    from chain B Asp8 (0.28 %), Gly17 (0.38 %) and Ser33 (0.45 %). Use `onechain.pdb` (the same coordinates as one chain) as
    the truth's reference (JH 24 Nov).
11. **Blank-chain / 4-digit resnum `RAMA_LINE` and `RAMA_OVERRIDE_MODULO = 9999` (24 Nov; SLURM 31115245):** broadened
    `RAMA_LINE` to `r'^[ A-Za-z0-9][ A-Za-z0-9] *-?[0-9]'` (scoring blank-chain PDBs and 4-digit residue numbers) and merged
    counter-fit's Mac1 fix (`RAMA_OVERRIDE_MODULO = 9999` instead of `64`, matching `$modulo` in `molprobify_v2.com` md5
    `e247bc5f` and `wE_v2.py` md5 `fdf62d77`; `1aho` `wE0_best` `54.2861`, `fmodelme.pdb` `39.5085`, and two-chain Mac1 +
    `His45`/`His86` overrides `70.9299` matched across tcsh and Python).
12. **Occupancy-weighted bond-ratio `nbN=bonds` (`nbratio=3.5`) and `NONBOND` `Nthings` overflow fix (6 Dec; SLURM 33400550, 33400851, 33401095, 33415304, 33415646):**
    - Across 8 distinct protein crystal folds (`51–432` aa, `1–10` conformers), occupancy-weighted first-shell vdW contacts
      (`< 1.2·r0`) per covalent bond (`B_all`, all filtered `.geo` bonds including `X–H`) stay near **`3.5`** whether riding H
      are present without waters (`3.29 ± 0.23`), with crystal waters (`3.71 ± 0.28`), or stripped so `mmtbx` uses united-atom
      radii (`3.72 ± 0.17`), while O-only waters add `0` bonds.
    - Added `nbN=bonds` and `nbratio=3.5` (`float > 0`, setting `N = nbratio · Σ min(occ_a, occ_b)` over all `BOND` in `filt`)
      and fixed the `occw=0` / `nbmode=bonds` zero-padding overflow where `len(pos) > N` allowed `NONBOND` `N` to grow past its
      target (`(posw, Nint)` in `wE_v2.py` md5 `dde4ed27`, `nb_fixedN` in `molprobify_v2.com` md5 `ae036bcb`).
    - Verified `0 / 364` default mismatches on `[N:v2-stability]`, `9 / 9` exact printed-digit matches across `molprobify_v2.com`,
      `score_files`, and in-process `mmtbx` (`best` `54.2861`, `fused` `110.9590`, `lotswrong` `836.4060` vs `831.6420` at
      `nbN=bonds`, and compressed `crush_q3` with `25,842` repulsive contacts keeping `NB_N` pinned at `1016` / `3397` / `1055`),
      and exact 6-decimal `K`-split conformer invariance (`16.224752` across `K ∈ {1, 2, 4, 5, 10}` at `occw=1 nbN=bonds round=0`).
13. **New defaults (`occw=1`, `nbN=bonds` with `nbratio=3.5`, `pnn=blend` with configurable singleton `p0=0.0027`) and `v20=1` preset (6 Dec; JH "make those the new default", "desired singleton p-value"; SLURM 33428026):**
    - Promoted `occw=1`, `nbN='bonds'` (`nbratio=3.5`), and `pnn='blend'` (`Pnn(z, N_g)·softPnna(z, N_g)` with
      `N_g = max(N, ln(2)/(−ln(1 − p0)))`, configurable via singleton two-sided tail probability `p0=0.0027`, alias `pnn_p0=`;
      `p0=1` disables the singleton floor; `pnn=soft3` accepted as an alias for `pnn=blend`) to the defaults of both
      `wE_v2.py` (md5 `45fc67de`) and `molprobify_v2.com` (md5 `7f4b6fdf`).
    - Added `v20=1` (`legacy=1`) preset restoring the Oct–Nov 2026 v2.0 defaults (`pnn=exact, occw=0, nbN=occ`, reproducing
      `54.2861` on `wE0 best`), and pinned `pnn='exact', nbN='occ'` inside `STABLE_PRESET` (`stable=1`) so existing `stable=1`
      benchmarks (`10.96` on `wE0 best`, `290.45` on `wE0 lotswrong`) stay unchanged unless overridden.
    - Across all 364 refined models of `[N:v2-stability]` (`SLURM 33428026`), the new default cuts `best_wE0` seed scatter by
      **5.1×** (`13.26 ± 0.115` vs `53.22 ± 0.592`; `bestH1` `sd = 0.167` vs `0.701`), gives **`0 / 16`** relabel arms with
      `t < -2` (`Thr57` `-0.3t`, `cac_best` `+0.1t`, `s14_rw` `0.0t`), retains near-truth separation (`Ser40` `+1.7t`, `RoPE`
      `+4.1t`, `Accepted2` `+7.0t`, `terwilliger6` `+11.0t`), and satisfies exact 6-decimal `K`-split conformer invariance out
      of the box (`260.891109` for `K ∈ {1, 2, 5}` on `1AHO.pdb` at `round=0`).
14. **Polynomial-free `pnn=blend` (`Pnn · Φ(|z| − z_50)`) and unified `counter-fit` merge (`clashsplit`, `idealeff`, `drop`) (6 Dec; JH "keep softPnna as a non-default legacy option"; SLURM 33438346):**
    - Replaced `softPnna`'s 6-constant `log10(N)` polynomial inside default `pnn=blend` (and the default Probe `CLASH` weight)
      with exact `Φ(|z| − z_50(N_g)) = 0.5·erfc((z_50(N_g) − |z|)/√2)` where `z_50(N_g) = √2·inverf(0.5^(1/N_g))`, keeping
      `softPnna` available as non-default legacy options `pnn=soft`, `pnn=blend_poly` (`soft3`), and `v20=1` (`legacy=1`) in both
      `wE_v2.py` (md5 `64552af0`; `53108602` before docstring update) and `molprobify_v2.com` (md5 `f0e8da1d`; `9ac4d200` before
      comment update).
    - Merged `counter-fit`'s 27 Nov factory options (`clashsplit=0|1`, `idealeff=FILE`, `drop=CATS` from `2656f144`) so
      `wE_v2/wE_v2.py` and `counter-fit/wE_v2.py` share one identical file (`md5 64552af0`), verified `5 / 5` printed-digit
      parity on `octamus1` (`wE0 best` `12.3480` / `13.4630` / `54.2861`, `wE0 lotswrong` `377.5810` / `836.4060`), and staged
      `/netapp/home/jamesh/projects/counterfeit/code_wEv2_dec06/`.
15. **The model's own H are scored by default (`ridingh=0`) (9 Dec; JH "we should definitely use as-provided H if possible",
    "Yes, make it default"; SLURM 33702730, 33752792, 33752888):**
    - Why: both scorers re-placed every H at its riding position before scoring (tcsh: phenix.geometry_minimization's
      default `minimization.riding_h=True`, which idealizes H even at `macro_cycles=0`; Python:
      `setup_riding_h_manager(idealize=True)`). mmtbx places a two-neighbour H from the parent's heavy-atom angle ideal
      (e.g. C–N–CA) plus the H-angle ideals, and calls it planar only if the three sum to within 0.05 rad of 360°. aquaref's
      AIMNet2 `idealeff=` edits change C–N–CA (121.7 → 116–129°) but no H angle, so 6 (7R2H) / 11 (7KR0) amide H went
      0.27–0.35 Å out of plane and 28 / 26 H lost their riding placement; those residues carried 93 / 94 % of a +59 / +53
      PLANE increase (`studies/aqideals_2026-12-08/FINDINGS.md`).
    - Change: new option `ridingh=0|1`, default 0 = the coordinates as provided. tcsh: `set ridingh = 0`,
      `geometry_minimization ... riding_h=$riding_h`; `wE_v2.py`: `setup_riding_h_manager(idealize=ridingh)` in
      `score_model`/`score_models` and `ModelScorer`, `ModelScorer.score_sites` skips `idealize_h_riding()` (the caller's H
      are scored as given), and `backend=cli` passes `riding_h=`. Presets `v20=1` and `stable=1` set `ridingh=1`, so they
      reproduce their earlier numbers (and counter-fit's `stable=1` trajectories keep re-placed H). `wE_v2.py` md5
      `7d1ee1c5` (`64552af0` before); `molprobify_v2.com` md5 `c22fbbe7` (`f0e8da1d` before).
    - Effect on the 364 models of `[N:v2-stability]` (`studies/ownH_2026-12-09/`, 33752792): own − riding mean −0.002, sd
      0.026, range −0.21 to +0.21 (af2_combo24, fused); only NONBOND and PLANE change. Seed scatter (best 12.1697 ± 0.101,
      bestH1 12.1739 ± 0.147), all 16 relabel arms and the wE0_dist row order are unchanged to the printed digits. No atom
      moves (largest coordinate change 0.000000 Å). With own H, AIMNet2 ideals change wE by +1.86 (7KR0) and +18.51 (7R2H)
      instead of +55.01 / +78.01, and PLANE is unchanged.
    - Tests (`studies/patch15_2026-12-09/`, 33752888), new default / `ridingh=1` / old default, tcsh = in-process = `backend=cli`
      to the printed digits: `wE0 best` 12.348 / 12.348 / 12.348; `fused` 34.7571 / 34.9453 / 34.9453; `lotswrong` 377.638 /
      377.581 / 377.581; 7R2H released 218.303 (all); 7KR0 released 460.848 / 461.318 / 461.318. `v20=1` (54.2861, 110.959,
      836.406, 372.881, 1053.05) and `stable=1` (10.9540573, 27.9800636, 290.4481111, 151.0849135, 322.0869945) equal the old
      files on all 5. tcsh and Python item lists agree apart from tied-rank order and the tcsh's value-0 underflow lines.
      `ModelScorer.score_sites()` = `score_model`; passing a model's own coordinates back in moves the last printed digit on
      some models (e.g. 12.348 → 12.3479), identically in 64552af0, so that is older behaviour, not this patch.
    - Not tested: models whose own H have nuclear X–H lengths, and models with partial or misplaced H.
