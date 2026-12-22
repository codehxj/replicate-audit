# ReplicateAudit 0.2.0

ReplicateAudit calibrates the differences among repeat-specific virtual cell predictions. The software estimates how much of those differences to keep when matching predictions to measured repeats is uncertain. The mean prediction for each gene and condition stays fixed. The original assignment audit remains available under `demo` and `run`.

## Install and try it

Use Python 3.10 or later in a separate environment. Run these commands from the repository root (02_Software in the submission archive). Use a fresh destination for each run.

    python -m pip install wheel/replicate_audit-0.2.0-py3-none-any.whl
    python -m replicate_audit calibrate-demo --out first_fit
    python examples/virtual_cell.py --out three_repeats
    python -m unittest discover -s tests -v

Alternatively use `python -m pip install .`. NumPy, pandas and SciPy are required. Dependency installation may need internet access. Analysis and HTML reports run locally on a CPU. The commands also work with the installed `replicate-audit` entry point.

Open first_fit/report.html in a browser with JavaScript enabled. The two-repeat SciPlex3 demonstration fits the Ridge predictor to all 45 drugs. The fitted retention should be 0.21357157. The slider compares the cost of a chosen retention against both endpoint optima on the fitting panel. Changing it leaves the saved model unchanged.

The second example generates three-repeat synthetic profiles. It fits on 20 perturbations, applies the fit to eight more with targets withheld, then scores the results. It checks mean preservation and writes sample NPZ files you can inspect.

## Fit, apply and evaluate

After running the second example, try a design in which matching is known.

    python -m replicate_audit fit three_repeats/training.npz --budget 0 --out known_fit
    python -m replicate_audit apply three_repeats/query.npz --model known_fit/fit.json --out transformed
    python -m replicate_audit evaluate three_repeats/test.npz --model known_fit/fit.json --out scored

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

    python -m replicate_audit fit ../03_Documentation_and_Data/inputs/ILD1_moments.csv --method source_residual --out ild_fit

Each row needs drug, block, method, m11, m12, m21, m22 and pred_spread. Entry mij is the mean squared error over genes between prediction i and target j. For two repeats pred_spread is the gene mean of (p1 − p2)² divided by four. Rows are weighted equally within each drug, then drugs equally. Extra columns are ignored. CSV fits assume labels 1 and 2 and carry no gene names. Check the gene axis externally before applying them. Summary data can recover scores and weights. Producing calibrated gene profiles requires predictions.

## Python API

    import replicate_audit as ra
    import numpy as np
    with np.load("three_repeats/training.npz", allow_pickle=False) as train:
        data = ra.from_profiles(**dict(train))
    model = ra.fit(data, scope="block", budget=1)
    with np.load("three_repeats/query.npz", allow_pickle=False) as query:
        out = model.transform(query["pred"], labels=query["labels"], genes=query["genes"])
    print(model.retention, model.metrics()["max_regret"], out.shape)

Minimax regret compares each retention with the best single coefficient for each admissible target order. If the goal is minimum worst-case absolute MSE, choose the clipped low-alignment optimum instead. With unrestricted swaps and two repeats this is the prediction mean. A single predicted profile supplies no within-condition contrast. The method cannot repair a biased condition mean or produce probability intervals.

## Optional comparison of two frozen models

    python -m replicate_audit demo --out audit_example
    python -m replicate_audit run ../03_Documentation_and_Data/inputs/ILD1_scores.csv --reference x_centered_split --candidate gene2vec_split --out audit_ild
    python examples/three_repeats.py

The audit uses the four loss entries per condition and model. Positive gain means lower loss for the candidate. The HTML controls let you inspect label changes. A count of possible assignments has no frequency interpretation. The audit works without pred_spread and leaves the input predictions intact.

## Import and export model predictions as CSV

Run this miniature example from the repository root (02_Software in the submission archive). All records in examples/csv are artificial. The targets deliberately have a different row order and gene order.

    python -m replicate_audit pack examples/csv/train.csv --targets examples/csv/targets.csv --out labelled
    python -m replicate_audit fit labelled/profiles.npz --out example_fit
    python -m replicate_audit pack examples/csv/query.csv --out unlabelled
    python -m replicate_audit apply unlabelled/profiles.npz --model example_fit/fit.json --out calibrated
    python -m replicate_audit unpack calibrated/calibrated.npz --out export

Each wide CSV starts with drug, block and repeat followed by unique gene headers. Matching uses exact trimmed string keys, including leading zeros. Rows may appear in any order. The adapter sorts conditions and repeats lexicographically and reorders target genes to match the prediction table. Supply query genes in the original prediction order. The result in export/profiles.csv has two rows with values (4.25, 4, 3.75) and (3.75, 4, 4.25). This is a format example with a known retention of 0.125. The software treats identifiers as text. When importing into a spreadsheet, set identifier columns to text.


## Repository contents

- `src/replicate_audit/`: calibration, assignment audit, command-line tools, bundled demonstration data and offline reports.
- `examples/`: synthetic profile workflows and CSV input examples.
- `tests/`: Python tests and JavaScript report tests.
- `wheel/`: installable version 0.2.0 wheel.
- `pyproject.toml`: package metadata and dependencies.

Commands referencing `../03_Documentation_and_Data/` require the accompanying submission archive; that directory is not part of this software-only repository. The bundled demonstration and synthetic examples can be run without it.

## Associated manuscript

Can Bai, Yongfu Zhu, Xie Cheng, Sheng Zhou, Xianjun Han, and Guoqi Zhu. *ReplicateAudit calibrates virtual cell predictions under uncertain replicate matching.* Manuscript prepared for submission to Cell Systems.

Correspondence: Xianjun Han (hxj@ahu.edu.cn) and Guoqi Zhu (guoqizhu@gmail.com).

## Funding

This study was funded by the Scientific Research Project of Anhui Provincial Department of Education (Grant No. 2025AHGXZK30666). This work was supported by the Anhui Provincial Research Program for the Inheritance and Innovation of Traditional Chinese Medicine (Grant No. 2026CCCX130).
