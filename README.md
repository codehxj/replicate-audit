# ReplicateAudit

**Version 0.2.0** · Python 3.10+ · CPU · [Installation](#installation) · [Quick start](#quick-start) · [CSV tutorial](#csv-tutorial) · [Python API](#python-api) · [Tests](#tests)

When a virtual cell model predicts several profiles for the same condition, the measured replicates may have been recorded in a different order. How much of the predicted variation should you retain if that pairing is uncertain?

ReplicateAudit fits a single **retention coefficient** on a calibration panel and applies it to new predictions without using their measured targets. It also compares two frozen models across possible replicate assignments.

| Goal | Start with | Result |
|---|---|---|
| Try the bundled SciPlex3 data | `calibrate-demo` | A fitted coefficient and interactive report |
| Calibrate your own predictions | `pack` → `fit` → `apply` → `unpack` | A CSV of calibrated profiles |
| Score held-out perturbations | `evaluate` | A comparison with fixed baselines |
| Check whether pairing changes a model ranking | `demo` or `run` | An assignment audit |

## Installation

Use Python 3.10 or newer. Pip installs NumPy ≥ 1.24, pandas ≥ 2.0 and SciPy ≥ 1.10. Installation may require internet access. The analyses and interactive HTML reports run locally without a GPU or a web server.

### 1. Get the repository

[Download the ZIP](https://github.com/codehxj/replicate-audit/archive/refs/heads/main.zip), extract it and open a terminal in the folder containing `pyproject.toml`. If you have Git, you can instead run these commands.

```bash
git clone https://github.com/codehxj/replicate-audit.git
cd replicate-audit
```

### 2. Create an isolated environment

**Windows PowerShell**

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**macOS or Linux**

```bash
python3 -m venv .venv
source .venv/bin/activate
```

Check that `python --version` reports 3.10 or later. If PowerShell blocks activation, use `.\.venv\Scripts\python.exe` in place of `python` in the commands below.

### 3. Install one way

For the packaged 0.2.0 version, install the [included wheel](wheel/replicate_audit-0.2.0-py3-none-any.whl) from the repository root.

```bash
python -m pip install wheel/replicate_audit-0.2.0-py3-none-any.whl
```

To build from the checked-out source, use `python -m pip install .` instead. For development, use `python -m pip install -e .` so edits under `src/` take effect immediately.

```bash
python -m replicate_audit --version
python -m replicate_audit --help
```

The version command should print `0.2.0`. The installed command `replicate-audit` is equivalent to `python -m replicate_audit`.

## Quick start

Use a fresh output directory for each run. The first command uses bundled data and needs no input files.

```bash
python -m replicate_audit calibrate-demo --out first_fit
```

Expected output on the two-repeat SciPlex3 panel of 45 drugs

```text
calibrate-demo | retention 0.21357157 | first_fit
```

Open `first_fit/report.html` in a browser with JavaScript enabled. Move the slider to compare your choice with the optimal retention at each alignment bound. The slider leaves the saved fit unchanged.

| File in `first_fit/` | What to inspect |
|---|---|
| `fit.json` | Saved coefficient and model metadata for application |
| `assignments.csv` | Replicate orders attaining the lower and upper alignment bounds |
| `curve.csv` | Values for plotting the retention curve |
| `report.html` | Interactive view of the trade-off |
| `manifest.json` | File hashes for reproducibility |

## How retention works

For each gene in each condition, let $m$ be the mean across predicted repeats and $p_r$ the prediction for repeat $r$. The calibrated value is $m + a(p_r - m)$, where $a$ is the fitted retention.

- At $a=0$, every repeat receives the condition mean.
- At $a=1$, every repeat keeps its original prediction.
- At $a=0.125$, predictions of 6 and 2 become 4.25 and 3.75. Their mean stays at 4.

The fit minimizes the largest excess mean squared error relative to the best coefficient for each allowed matching. The demo keeps about 21.36% of each deviation from the mean. This percentage measures retained contrast, not the probability that the labels are correct.

## CSV tutorial

Run from the repository root. Start with [training predictions](examples/csv/train.csv), [targets](examples/csv/targets.csv) and [query predictions](examples/csv/query.csv). All records in examples/csv are artificial. The targets deliberately have a different row order and gene order.

```bash
python -m replicate_audit pack examples/csv/train.csv --targets examples/csv/targets.csv --out labelled
python -m replicate_audit fit labelled/profiles.npz --out example_fit
python -m replicate_audit pack examples/csv/query.csv --out unlabelled
python -m replicate_audit apply unlabelled/profiles.npz --model example_fit/fit.json --out calibrated
python -m replicate_audit unpack calibrated/calibrated.npz --out export
```

Each wide CSV starts with drug, block and repeat followed by unique gene headers. Matching uses exact trimmed string keys, including leading zeros. Rows may appear in any order. The adapter sorts conditions and repeats lexicographically and reorders target genes to match the prediction table. Supply query genes in the original prediction order. The result in export/profiles.csv has two rows with values (4.25, 4, 3.75) and (3.75, 4, 4.25). This is a format example with a known retention of 0.125. The software treats identifiers as text. When importing into a spreadsheet, set identifier columns to text.

## Three-repeat example

```bash
python examples/virtual_cell.py --out three_repeats
```

This example generates synthetic data, fits on 20 perturbations, applies the coefficient to eight held-out perturbations and checks that their mean profiles are unchanged. It also writes the NPZ inputs used below.

## Fit, apply and evaluate

After running the three-repeat example, try a design in which matching is known.

```bash
python -m replicate_audit fit three_repeats/training.npz --budget 0 --out known_fit
python -m replicate_audit apply three_repeats/query.npz --model known_fit/fit.json --out transformed
python -m replicate_audit evaluate three_repeats/test.npz --model known_fit/fit.json --out scored
```

NPZ keys must contain finite numeric data or one-dimensional metadata arrays. Use NumPy Unicode strings for identifiers. Object arrays requiring pickle are unsupported.

| Key | Dimensions | Meaning |
|---|---|---|
| pred | N × K × G | Frozen predictions, one profile for each repeat and condition |
| drug, block | N each | Perturbation and design block. The pair must uniquely identify a row |
| labels | K | Unique, ordered replicate names, K ≥ 2 |
| genes | G | Unique feature names in prediction order |
| truth | N × K × G | Observed targets in the same row and nominal repeat order, only for fit and evaluate |
| target_genes | G | Exact feature order of truth, only for fit and evaluate |

Use the same upstream model, units and feature order for all three steps. Align condition keys and nominal repeat names before making the arrays. A shared label vector declares that alignment. The software cannot recover a mislabelled input. An individual cell, an ensemble draw and a measured replicate have different interpretations. Use predictions for the experimental repeat units of interest.

The default scope allows a separate target permutation in each block. A permutation affects every drug in the block. Use `--scope global` for a single common permutation or `--groups groups.json` for an exhaustive map from blocks to linked groups, for example `{"day1a":"day1","day1b":"day1","day2":"day2"}`. Set `--budget q` to allow at most q groups with a nonidentity order. Omitting it allows all groups to switch. Choose the design before inspecting evaluation targets. The budget describes possible linkage errors, with no probability attached.

A fit produces fit.json, assignments.csv, curve.csv and report.html. Each workflow writes a manifest with hashes. The low and high orders are scenarios that attain the alignment bounds. Application reads the coefficient, leaves the order intact and writes calibrated.npz with the transformed pred and original labels, drug, block and genes. The apply command rejects a truth key. Evaluation requires disjoint drug identities, the same set of blocks and matching feature metadata. The file evaluation.csv compares the frozen retention with raw, mean, half, quarter and training identity-optimal retention. Read the retention column for the actual coefficient used. The aligned_weight column describes the retrospective optimum on the scored panel and must never be used as a deployment choice.

## Fit from a two-repeat loss archive

```bash
python -m replicate_audit fit src/replicate_audit/moments.csv --method source_residual --out archive_fit
```

Each row needs drug, block, method, m11, m12, m21, m22 and pred_spread. Entry mij is the mean squared error over genes between prediction i and target j. For two repeats pred_spread is the gene mean of (p1 − p2)² divided by four. Rows are weighted equally within each drug, then drugs equally. Extra columns are ignored. CSV fits assume labels 1 and 2 and carry no gene names. Check the gene axis externally before applying them. Summary data can recover scores and weights. Producing calibrated gene profiles requires predictions.

## Python API

```python
import replicate_audit as ra
import numpy as np
with np.load("three_repeats/training.npz", allow_pickle=False) as train:
    data = ra.from_profiles(**dict(train))
model = ra.fit(data, scope="block", budget=1)
with np.load("three_repeats/query.npz", allow_pickle=False) as query:
    out = model.transform(query["pred"], labels=query["labels"], genes=query["genes"])
print(model.retention, model.metrics()["max_regret"], out.shape)
```

Minimax regret compares each retention with the best single coefficient for each admissible target order. If the goal is minimum worst-case absolute MSE, choose the clipped low-alignment optimum instead. With unrestricted swaps and two repeats this is the prediction mean. A single predicted profile supplies no within-condition contrast. The method cannot repair a biased condition mean or produce probability intervals.

## Optional comparison of two frozen models

```bash
python -m replicate_audit demo --out audit_example
python -m replicate_audit run src/replicate_audit/demo.csv --reference x_centered_split --candidate gene2vec_split --out comparison
python examples/three_repeats.py
```

The audit uses the four loss entries per condition and model. Positive gain means lower loss for the candidate. The HTML controls let you inspect label changes. A count of possible assignments has no frequency interpretation. The audit works without pred_spread and leaves the input predictions intact.

## Tests

From the repository root, run the Python tests with the package installed.

```bash
python -m unittest discover -s tests -v
```

To check the interactive controls, first generate `first_fit` and `audit_example` with the two demo commands above. These optional checks require Node.js.

```bash
node tests/test_calibration.js first_fit/report.html
node tests/test_report.js audit_example/report.html
```

## Troubleshooting

| Symptom | What to check |
|---|---|
| Python cannot import `replicate_audit` | Run `python -m pip show replicate-audit` in the same environment as the analysis. |
| An example file cannot be found | Change to the directory containing `examples/` and `pyproject.toml`. A wheel-only installation includes the built-in demos but omits the example scripts. |
| The output directory already exists | Choose a new path for `--out` to preserve earlier results. |
| Application rejects the query | Remove measured targets from the query and verify that labels and genes match the fit in order. |
| Evaluation rejects the panel | Check for overlapping training and evaluation drugs and missing or extra blocks. |

## Repository contents

- `src/replicate_audit/`: calibration, assignment audit, command-line tools, bundled demonstration data and offline reports.
- `examples/`: synthetic profile workflows and CSV input examples.
- `tests/`: Python tests and JavaScript report tests.
- `wheel/`: installable version 0.2.0 wheel.
- `pyproject.toml`: package metadata and dependencies.

## Associated manuscript

Can Bai, Yongfu Zhu, Xie Cheng, Sheng Zhou, Xianjun Han, and Guoqi Zhu. *ReplicateAudit calibrates virtual cell predictions under uncertain replicate matching.* Manuscript prepared for submission to Cell Systems.

Correspondence: Xianjun Han (hxj@ahu.edu.cn) and Guoqi Zhu (guoqizhu@gmail.com).

## Funding

This study was funded by the Scientific Research Project of Anhui Provincial Department of Education (Grant No. 2025AHGXZK30666). This work was supported by the Anhui Provincial Research Program for the Inheritance and Innovation of Traditional Chinese Medicine (Grant No. 2026CCCX130).
