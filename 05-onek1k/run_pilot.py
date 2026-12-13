#!/usr/bin/env python3
"""Bounded OneK1K calibration pilot using CELLxGENE Census.

This script queries a small real-data slice from the processed OneK1K dataset.
It never downloads or writes the full atlas. Raw donor identifiers and selected
matrices stay in memory; only aggregate result tables are written.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import scanpy as sc
import cellxgene_census
from scipy.optimize import minimize_scalar
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, log_loss
from sklearn.preprocessing import StandardScaler

DATASET_ID = "3faad104-2ab8-4434-816d-474d8d2641db"
CENSUS_VERSION = "2025-11-08"
LABELS = [
    "naive B cell",
    "CD14-positive monocyte",
    "natural killer cell",
    "central memory CD4-positive, alpha-beta T cell",
]
MARKERS = [
    "MS4A1", "CD79A", "CD79B", "CD37", "CD74", "HLA-DRA", "CD22", "CD83",
    "CD14", "LYZ", "LST1", "S100A8", "S100A9", "FCN1", "CTSD", "CTSS",
    "FCER1G", "TYMP", "LGALS3", "CTSC", "NKG7", "GNLY", "PRF1", "GZMB",
    "GZMH", "KLRD1", "TRBC1", "TRBC2", "CCL5", "XCL1", "XCL2", "IL7R",
    "CCR7", "LTB", "MAL", "LTB", "NOSIP", "MALAT1", "B2M", "IL32", "LTB",
]


def _softmax(logits: np.ndarray, temperature: float = 1.0) -> np.ndarray:
    z = np.asarray(logits, dtype=float) / float(temperature)
    z = z - np.max(z, axis=1, keepdims=True)
    e = np.exp(z)
    return e / np.sum(e, axis=1, keepdims=True)


def multiclass_brier(y_true: Iterable[str], proba: np.ndarray, classes: np.ndarray) -> float:
    y = np.asarray(list(y_true))
    one_hot = np.zeros_like(proba, dtype=float)
    for i, label in enumerate(y):
        one_hot[i, np.flatnonzero(classes == label)[0]] = 1.0
    return float(np.mean(np.sum((proba - one_hot) ** 2, axis=1)))


def expected_calibration_error(
    y_true: Iterable[str], proba: np.ndarray, classes: np.ndarray, bins: int = 10
) -> float:
    y = np.asarray(list(y_true))
    confidence = np.max(proba, axis=1)
    predicted = classes[np.argmax(proba, axis=1)]
    correct = (predicted == y).astype(float)
    edges = np.linspace(0.0, 1.0, bins + 1)
    ece = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        in_bin = (confidence >= lo) & ((confidence < hi) if hi < 1 else (confidence <= hi))
        if np.any(in_bin):
            ece += float(np.mean(in_bin)) * abs(float(np.mean(confidence[in_bin])) - float(np.mean(correct[in_bin])))
    return float(ece)


def evaluate(y_true: Iterable[str], proba: np.ndarray, classes: np.ndarray) -> dict[str, float]:
    y = np.asarray(list(y_true))
    pred = classes[np.argmax(proba, axis=1)]
    return {
        "accuracy": float(accuracy_score(y, pred)),
        "macro_f1": float(f1_score(y, pred, labels=classes, average="macro", zero_division=0)),
        "log_loss": float(log_loss(y, proba, labels=classes)),
        "brier": multiclass_brier(y, proba, classes),
        "ece_10bin": expected_calibration_error(y, proba, classes, bins=10),
        "n_cells": int(len(y)),
    }


def choose_temperature(logits: np.ndarray, y_true: np.ndarray, classes: np.ndarray) -> float:
    def objective(log_temperature: float) -> float:
        p = _softmax(logits, temperature=float(np.exp(log_temperature)))
        return log_loss(y_true, p, labels=classes)

    result = minimize_scalar(objective, bounds=(-3.0, 3.0), method="bounded", options={"xatol": 1e-4})
    return float(np.exp(result.x))


def donor_bootstrap(
    y_true: np.ndarray,
    proba: np.ndarray,
    donors: np.ndarray,
    classes: np.ndarray,
    seed: int,
    n_boot: int = 500,
) -> dict[str, float]:
    unique_donors = np.array(sorted(pd.unique(donors)), dtype=object)
    rng = np.random.default_rng(seed)
    values = {"accuracy": [], "log_loss": [], "ece_10bin": []}
    for _ in range(n_boot):
        sampled = rng.choice(unique_donors, size=len(unique_donors), replace=True)
        rows = np.concatenate([np.flatnonzero(donors == d) for d in sampled])
        m = evaluate(y_true[rows], proba[rows], classes)
        for key in values:
            values[key].append(m[key])
    out: dict[str, float] = {}
    for key, vals in values.items():
        out[f"{key}_donor_bootstrap_mean"] = float(np.mean(vals))
        out[f"{key}_donor_bootstrap_ci_low"] = float(np.quantile(vals, 0.025))
        out[f"{key}_donor_bootstrap_ci_high"] = float(np.quantile(vals, 0.975))
    return out


def _safe_filter_values(values: list[str]) -> str:
    return "[" + ",".join(repr(v) for v in values) + "]"


def fetch_onek1k_slice(
    seed: int, n_donors: int, max_cells_per_donor_label: int
) -> tuple[object, pd.DataFrame, dict[str, object]]:
    census = cellxgene_census.open_soma(census_version=CENSUS_VERSION)
    label_filter = _safe_filter_values(LABELS)
    obs_filter = (
        f"dataset_id == {DATASET_ID!r} and is_primary_data == True "
        f"and cell_type in {label_filter}"
    )
    obs = cellxgene_census.get_obs(
        census,
        "homo_sapiens",
        value_filter=obs_filter,
        column_names=["soma_joinid", "donor_id", "cell_type"],
    )
    donor_label_counts = obs.groupby(["donor_id", "cell_type"], observed=True).size().unstack(fill_value=0)
    eligible = donor_label_counts.loc[(donor_label_counts > 0).all(axis=1)].index.astype(str).tolist()
    if len(eligible) < n_donors:
        census.close()
        raise RuntimeError(f"Only {len(eligible)} donors have all requested labels; need {n_donors}.")
    rng = np.random.default_rng(seed)
    eligible = sorted(eligible)
    rng.shuffle(eligible)
    chosen = eligible[:n_donors]
    n_train = n_donors // 2
    n_cal = n_donors // 4
    split_by_donor = {
        d: ("train" if i < n_train else "calibration" if i < n_train + n_cal else "test")
        for i, d in enumerate(chosen)
    }
    obs = obs[obs["donor_id"].astype(str).isin(chosen)].copy()
    obs["split"] = obs["donor_id"].astype(str).map(split_by_donor)
    obs = (
        obs.sort_values(["split", "donor_id", "cell_type", "soma_joinid"])
        .groupby(["split", "donor_id", "cell_type"], observed=True, group_keys=False)
        .head(max_cells_per_donor_label)
        .reset_index(drop=True)
    )
    feature_names = cellxgene_census.get_var(
        census,
        "homo_sapiens",
        value_filter=f"feature_name in {_safe_filter_values(sorted(set(MARKERS)))}",
        column_names=["feature_id", "feature_name"],
    )
    feature_names = feature_names.drop_duplicates("feature_name", keep="first")
    if len(feature_names) < 20:
        census.close()
        raise RuntimeError(f"Only {len(feature_names)} marker genes were found in Census.")
    ids = obs["soma_joinid"].astype(int).tolist()
    gene_ids = feature_names["feature_id"].tolist()
    adata = cellxgene_census.get_anndata(
        census,
        "homo_sapiens",
        obs_value_filter=f"soma_joinid in [{','.join(str(x) for x in ids)}]",
        var_value_filter=f"feature_id in {gene_ids!r}",
        obs_column_names=["soma_joinid", "donor_id", "cell_type"],
        var_column_names=["feature_name"],
    )
    census.close()
    adata.obs["donor_id"] = adata.obs["donor_id"].astype(str)
    adata.obs["split"] = adata.obs["donor_id"].map(split_by_donor).astype(str)
    adata.obs["label"] = adata.obs["cell_type"].astype(str)
    adata.var["feature_name"] = adata.var["feature_name"].astype(str)
    adata.var_names = adata.var["feature_name"].astype(str)
    # The retrieval is a set query. Reindexing from metadata guarantees labels and splits
    # are aligned with the exact selected observation IDs, without using expression values.
    selected = obs.set_index("soma_joinid")
    if "soma_joinid" in adata.obs:
        retrieved_ids = adata.obs["soma_joinid"].astype(int).to_numpy()
        selected = selected.reindex(retrieved_ids)
        adata.obs["donor_id"] = selected["donor_id"].astype(str).to_numpy()
        adata.obs["cell_type"] = selected["cell_type"].astype(str).to_numpy()
        adata.obs["split"] = selected["split"].astype(str).to_numpy()
        adata.obs["label"] = selected["cell_type"].astype(str).to_numpy()
    if adata.n_obs != len(obs):
        raise RuntimeError(f"Expression rows {adata.n_obs} do not match selected metadata rows {len(obs)}.")
    details = {
        "dataset_id": DATASET_ID,
        "census_version": CENSUS_VERSION,
        "labels": LABELS,
        "markers_requested": sorted(set(MARKERS)),
        "markers_retrieved": sorted(feature_names["feature_name"].tolist()),
        "n_eligible_donors": int(len(eligible)),
        "n_selected_donors": int(n_donors),
        "selected_donor_counts_by_split": {k: int(v) for k, v in pd.Series(split_by_donor).value_counts().to_dict().items()},
        "selected_cells_by_split": {k: int(v) for k, v in obs["split"].value_counts().to_dict().items()},
        "selected_cells_by_label": {
            k: int(v)
            for k, v in obs["cell_type"].value_counts().to_dict().items()
            if int(v) > 0
        },
        "max_cells_per_donor_label": int(max_cells_per_donor_label),
    }
    return adata, obs, details


def run(args: argparse.Namespace) -> dict[str, object]:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    adata, selected_obs, details = fetch_onek1k_slice(args.seed, args.n_donors, args.max_cells_per_donor_label)
    # Scanpy performs the count normalization and log transform on the real sparse slice.
    adata.X = adata.X.astype(np.float32)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    split = adata.obs["split"].to_numpy()
    y = adata.obs["label"].to_numpy()
    donors = adata.obs["donor_id"].to_numpy()
    classes = np.array(LABELS, dtype=object)
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    train = split == "train"
    calibration = split == "calibration"
    test = split == "test"
    scaler = StandardScaler(with_mean=True, with_std=True)
    X_train = scaler.fit_transform(X[train])
    X_cal = scaler.transform(X[calibration])
    X_test = scaler.transform(X[test])
    # lbfgs uses the multinomial objective automatically for four classes in
    # current scikit-learn; avoid the removed multi_class keyword.
    model = LogisticRegression(max_iter=1000, solver="lbfgs", random_state=args.seed)
    model.fit(X_train, y[train])
    logits_cal = model.decision_function(X_cal)
    logits_test = model.decision_function(X_test)
    p_uncal = model.predict_proba(X_test)
    temperature = choose_temperature(logits_cal, y[calibration], model.classes_)
    p_temp = _softmax(logits_test, temperature=temperature)
    train_prior = np.array([(y[train] == c).mean() for c in model.classes_], dtype=float)
    p_majority = np.repeat(train_prior[None, :], int(test.sum()), axis=0)
    metrics = []
    for name, p in [("majority_prior", p_majority), ("logistic_uncalibrated", p_uncal), ("logistic_temperature_scaled", p_temp)]:
        row = {"model": name, "temperature": temperature if name.endswith("temperature_scaled") else 1.0}
        row.update(evaluate(y[test], p, model.classes_))
        row.update(donor_bootstrap(y[test], p, donors[test], model.classes_, args.seed + 1000, args.bootstrap_reps))
        metrics.append(row)
    metrics_df = pd.DataFrame(metrics)
    metrics_df.to_csv(outdir / "pilot_metrics.csv", index=False)
    donor_rows = []
    for rank, donor in enumerate(sorted(pd.unique(donors[test])), start=1):
        rows = test & (donors == donor)
        m = evaluate(y[rows], p_temp[np.flatnonzero(donors[test] == donor)], model.classes_)
        donor_rows.append({"test_donor_rank": rank, "n_cells": int(rows.sum()), "accuracy": m["accuracy"], "log_loss": m["log_loss"], "ece_10bin": m["ece_10bin"]})
    pd.DataFrame(donor_rows).to_csv(outdir / "pilot_donor_summary.csv", index=False)
    details.update({
        "seed": int(args.seed),
        "bootstrap_reps": int(args.bootstrap_reps),
        "n_cells_retrieved": int(adata.n_obs),
        "n_features_retrieved": int(adata.n_vars),
        "temperature_fit_on": "calibration donors only",
        "model_fit_on": "train donors only",
        "test_donor_ids_written": False,
        "temperature": temperature,
    })
    (outdir / "pilot_metadata.json").write_text(json.dumps(details, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return details


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--outdir", default=".")
    p.add_argument("--seed", type=int, default=20261213)
    p.add_argument("--n-donors", type=int, default=48)
    p.add_argument("--max-cells-per-donor-label", type=int, default=8)
    p.add_argument("--bootstrap-reps", type=int, default=500)
    return p.parse_args()


if __name__ == "__main__":
    run(parse_args())
