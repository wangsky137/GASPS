#!/usr/bin/env python3
"""Create a reproducible, analysis-sized H5AD subset without loading the full atlas."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


def choose(values: np.ndarray, maximum: int, rng: np.random.Generator) -> np.ndarray:
    values = np.asarray(values, dtype=int)
    if len(values) <= maximum:
        return values
    return rng.choice(values, size=maximum, replace=False)


def choose_by_group(
    obs: pd.DataFrame,
    mask: pd.Series | np.ndarray,
    groups: list[str],
    maximum: int,
    rng: np.random.Generator,
) -> np.ndarray:
    frame = obs.loc[np.asarray(mask), groups].copy()
    frame["position"] = np.flatnonzero(np.asarray(mask))
    selected: list[np.ndarray] = []
    for _, group in frame.groupby(groups, observed=True, dropna=False):
        selected.append(choose(group["position"].to_numpy(), maximum, rng))
    return np.unique(np.concatenate(selected)) if selected else np.array([], dtype=int)


def choose_balanced_across_groups(
    obs: pd.DataFrame,
    mask: pd.Series | np.ndarray,
    group: str,
    maximum: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Round-robin cells across samples so large samples cannot dominate a group."""
    frame = obs.loc[np.asarray(mask), [group]].copy()
    frame["position"] = np.flatnonzero(np.asarray(mask))
    buckets = [
        rng.permutation(value["position"].to_numpy(dtype=int))
        for _, value in frame.groupby(group, observed=True, dropna=False)
    ]
    offsets = np.zeros(len(buckets), dtype=int)
    selected: list[int] = []
    while len(selected) < maximum:
        active = False
        for index in rng.permutation(len(buckets)):
            if offsets[index] < len(buckets[index]):
                selected.append(int(buckets[index][offsets[index]]))
                offsets[index] += 1
                active = True
                if len(selected) == maximum:
                    break
        if not active:
            break
    return np.asarray(selected, dtype=int)


def choose_training_by_cell_type(
    obs: pd.DataFrame,
    maximum_per_type: int,
    rng: np.random.Generator,
) -> np.ndarray:
    selected: list[np.ndarray] = []
    working = obs[["cell_type_predicted", "sample"]].copy()
    working["position"] = np.arange(len(obs))
    working = working.dropna(subset=["cell_type_predicted", "sample"])
    for _, cell_type in working.groupby("cell_type_predicted", observed=True):
        sample_groups = list(cell_type.groupby("sample", observed=True))
        quota = max(1, math.ceil(maximum_per_type / max(1, len(sample_groups))))
        first_pass: list[int] = []
        for _, sample in sample_groups:
            first_pass.extend(choose(sample["position"].to_numpy(), quota, rng).tolist())
        first_pass_array = np.unique(np.asarray(first_pass, dtype=int))
        if len(first_pass_array) > maximum_per_type:
            first_pass_array = choose(first_pass_array, maximum_per_type, rng)
        elif len(first_pass_array) < maximum_per_type:
            remaining = np.setdiff1d(
                cell_type["position"].to_numpy(), first_pass_array, assume_unique=False
            )
            supplement = choose(
                remaining, min(maximum_per_type - len(first_pass_array), len(remaining)), rng
            )
            first_pass_array = np.unique(np.concatenate([first_pass_array, supplement]))
        selected.append(first_pass_array)
    return np.unique(np.concatenate(selected)) if selected else np.array([], dtype=int)


def add_reason(reasons: dict[int, set[str]], positions: np.ndarray, reason: str) -> None:
    for position in positions:
        reasons.setdefault(int(position), set()).add(reason)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--selection-out", required=True)
    parser.add_argument("--training-per-type", type=int, default=1200)
    parser.add_argument("--validation-per-stratum", type=int, default=30)
    parser.add_argument("--mutation-per-group", type=int, default=1000)
    parser.add_argument("--clone-malignant", type=int, default=500)
    parser.add_argument("--clone-reference", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20260810)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    atlas = ad.read_h5ad(args.input, backed="r")
    obs = atlas.obs.copy()
    required = {
        "sample", "cell_type_predicted", "tumor_stage", "uicc_stage", "study",
        "origin", "disease", "EGFR_mutation", "TP53_mutation", "KRAS_mutation",
    }
    missing = sorted(required.difference(obs.columns))
    if missing:
        raise ValueError(f"Missing atlas metadata: {', '.join(missing)}")

    reasons: dict[int, set[str]] = {}
    training = choose_training_by_cell_type(obs, args.training_per_type, rng)
    add_reason(reasons, training, "TFIDF_training")

    cancer = obs["disease"].isin(
        ["lung adenocarcinoma", "squamous cell lung carcinoma", "non-small cell lung carcinoma"]
    ) & obs["origin"].isin(["tumor_primary", "tumor_metastasis"])
    mutation_luad_tumor = obs["disease"].eq("lung adenocarcinoma") & obs["origin"].isin(
        ["tumor_primary", "tumor_metastasis"]
    )
    epithelial = obs["cell_type_predicted"].isin(
        ["Epithelial cell malignant", "Alveolar cell type 1"]
    )
    validation_obs = obs.copy()
    validation_obs["truth"] = np.where(
        validation_obs["cell_type_predicted"].eq("Epithelial cell malignant"),
        "Malignant", "Non-malignant epithelial",
    )
    validation = choose_by_group(
        validation_obs, cancer & epithelial, ["sample", "truth"],
        args.validation_per_stratum, rng,
    )
    add_reason(reasons, validation, "malignancy_validation")

    malignant = obs["cell_type_predicted"].eq("Epithelial cell malignant")
    for gene in ("EGFR", "KRAS", "TP53"):
        mutation_column = f"{gene}_mutation"
        for status in ("mutated", "not mutated"):
            mutation = choose_balanced_across_groups(
                obs,
                mutation_luad_tumor & malignant & obs[mutation_column].eq(status),
                "sample",
                args.mutation_per_group,
                rng,
            )
            add_reason(reasons, mutation, f"mutation_validation:{gene}:{status}")

    double_mutant = malignant & obs["EGFR_mutation"].eq("mutated") & obs["TP53_mutation"].eq("mutated")
    malignant_counts = obs.loc[double_mutant].groupby("sample", observed=True).size()
    reference_counts = obs.loc[obs["cell_type_predicted"].eq("Fibroblast")].groupby(
        "sample", observed=True
    ).size()
    eligible = pd.DataFrame({"malignant": malignant_counts, "reference": reference_counts}).fillna(0)
    eligible = eligible[(eligible["malignant"] >= 100) & (eligible["reference"] >= 50)]
    clone_basis = "EGFR_TP53_annotated"
    if eligible.empty:
        malignant_counts = obs.loc[malignant].groupby("sample", observed=True).size()
        eligible = pd.DataFrame({"malignant": malignant_counts, "reference": reference_counts}).fillna(0)
        eligible = eligible[(eligible["malignant"] >= 100) & (eligible["reference"] >= 50)]
        clone_basis = "CNV_reference_eligible_fallback"
    if not eligible.empty:
        clone_sample = str(eligible.sort_values("malignant", ascending=False).index[0])
        clone_tumor = choose(
            np.flatnonzero((obs["sample"].astype(str) == clone_sample) & malignant),
            args.clone_malignant, rng,
        )
        clone_reference = choose(
            np.flatnonzero(
                (obs["sample"].astype(str) == clone_sample)
                & obs["cell_type_predicted"].eq("Fibroblast")
            ),
            args.clone_reference, rng,
        )
        add_reason(reasons, clone_tumor, f"inferCNV_tumor:{clone_basis}")
        add_reason(reasons, clone_reference, f"inferCNV_reference:{clone_basis}")

    selected = np.asarray(sorted(reasons), dtype=int)
    if not len(selected):
        raise RuntimeError("Cell selection was empty")
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    selection_path = Path(args.selection_out)
    selection_path.parent.mkdir(parents=True, exist_ok=True)

    selection = obs.iloc[selected].copy()
    selection.insert(0, "cell", selection.index.astype(str))
    selection.insert(1, "atlas_position", selected)
    selection.insert(2, "selection_reason", [",".join(sorted(reasons[i])) for i in selected])
    selection.to_csv(selection_path, sep="\t", index=False)

    print(f"Materializing {len(selected):,} of {atlas.n_obs:,} cells", flush=True)
    subset = atlas[selected, :].to_memory()
    subset.write_h5ad(output_path, compression="lzf")
    atlas.file.close()
    print(f"Wrote subset: {output_path} ({output_path.stat().st_size:,} bytes)", flush=True)
    print(f"Wrote selection audit: {selection_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
