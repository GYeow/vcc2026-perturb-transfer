#!/usr/bin/env python3
"""Generate predictions for the 2026 Virtual Cell Challenge final submission.

Use prepared public perturbation summaries and the official D/E/F controls.
See README.md for input formats and usage.
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

SEED = 0
N_CELLS = 400
BASE_TRIALS = 300
MIN_KD = 0.5
KEEP_TARGET = 0.15
PSEUDOCOUNT = 0.1
LFC_CLIP = 3.0
CONTEXTS = ("D", "E", "F")
# Fixed inventory, in the same accumulation order as the submitted method.
SOURCES = (
    "replogle_nadig/K562_gwps",
    "vcc2025_h1/H1",
    "xatlas_orion/HCT116",
    "xatlas_orion/HEK293T",
)


def dense(matrix):
    return matrix.toarray() if sp.issparse(matrix) else np.asarray(matrix)


def read_panel(controls):
    """Keep the official target order: it also determines random-number use."""
    genes = pd.read_csv(controls / "gene_names.csv").iloc[:, 0].astype(str).tolist()
    targets = pd.read_csv(controls / "pert_counts.csv")["target_gene"].astype(str).tolist()
    if len(genes) != 18533 or len(set(genes)) != 18533:
        raise ValueError("Expected 18,533 unique genes, with a CSV header.")
    if len(targets) != 300 or len(set(targets)) != 300 or not set(targets) <= set(genes):
        raise ValueError("Expected 300 unique target genes present in the gene list.")
    return genes, targets


def build_effects(sources, genes, targets):
    """Estimate one log2 fold-change vector per target, shared by D/E/F."""
    numerator = {t: np.zeros(len(genes)) for t in targets}
    denominator = {t: np.zeros(len(genes)) for t in targets}
    coverage = {t: [] for t in targets}
    for source in SOURCES:
        path = sources / (source + "_pseudobulk.h5ad")
        pb = ad.read_h5ad(path)
        if list(pb.var_names) != genes:
            raise ValueError(f"Gene order differs: {path}")
        labels = pb.obs["target_gene"].astype(str).values
        hits = [t for t in targets if t in set(labels)]
        kd = (
            pd.read_csv(sources / (source + "_perturbation_summary.csv"))
            .drop_duplicates("target_gene").set_index("target_gene")["kd_frac"]
        )
        measured = pb.var["measured"].astype(bool).values
        has_control = "non-targeting" in set(labels)
        cp = None
        # These formats intentionally match the original, frozen pseudobulks.
        if "mean_cp10k" in pb.layers and has_control:
            cp = dense(pb.layers["mean_cp10k"])
        elif "lfc_vs_ntc" in pb.layers or "log2fc_vs_ntc" in pb.layers:
            layer = "lfc_vs_ntc" if "lfc_vs_ntc" in pb.layers else "log2fc_vs_ntc"
            source_lfc = pb.layers[layer]
        elif has_control:
            counts = sp.csr_matrix(pb.X, dtype=np.float64)
            totals = np.asarray(counts.sum(1)).ravel()
            cp = dense(sp.diags(1e4 / np.maximum(totals, 1)) @ counts)
        else:
            raise ValueError(f"No usable response layer or control: {path}")
        control = cp[np.where(labels == "non-targeting")[0][0]] if cp is not None else None
        n_used = 0
        for target in hits:
            weight = float(kd.get(target, np.nan))
            if not np.isfinite(weight) or weight < MIN_KD:
                continue
            row = np.where(labels == target)[0][0]
            effect = (
                np.log2((cp[row] + PSEUDOCOUNT) / (control + PSEUDOCOUNT))
                if cp is not None else dense(source_lfc[row]).ravel()
            )
            effect = np.clip(np.nan_to_num(effect), -LFC_CLIP, LFC_CLIP)
            weights = weight * measured
            numerator[target] += weights * effect
            denominator[target] += weights
            coverage[target].append(source.rsplit("/", 1)[-1])
            n_used += 1
        print(f"{source}: {n_used}/{len(hits)} targets accepted", flush=True)
    effects = {
        t: np.where(
            denominator[t] > 0,
            numerator[t] / np.maximum(denominator[t], 1e-9),
            0.0,
        )
        for t in targets
    }
    return effects, coverage


def select_base_cells(counts, rng):
    """Choose the most representative of 300 candidate sets of 400 controls."""
    reference = np.log1p(
        np.asarray(counts.sum(0)).ravel() / max(counts.sum(), 1) * 1e4
    )
    best, best_distance = None, np.inf
    for _ in range(BASE_TRIALS):
        candidate = rng.choice(counts.shape[0], N_CELLS, replace=counts.shape[0] < N_CELLS)
        sample = counts[candidate]
        profile = np.log1p(
            np.asarray(sample.sum(0)).ravel() / max(sample.sum(), 1) * 1e4
        )
        distance = float(((profile - reference) ** 2).sum())
        if distance < best_distance:
            best, best_distance = candidate, distance
    print(f"  control selection distance: {best_distance:.3f}", flush=True)
    return best


def generate_context(path, context, genes, targets, effects, rng):
    """Edit the context's own controls using the transferred fold changes."""
    control = ad.read_h5ad(path)
    if list(control.var_names) != genes:
        control = control[:, genes].copy()
    if control.obs["context"].astype(str).unique().tolist() != [context]:
        raise ValueError(f"Wrong context labels in {path}")
    control = control[control.obs["target_gene"].astype(str) == "non-targeting"]
    if control.n_obs == 0:
        raise ValueError(f"No non-targeting controls in {path}")
    counts = sp.csr_matrix(control.X)  # Preserve source dtype and summation behavior.
    mean_counts = np.asarray(counts.mean(0)).ravel()
    mean_depth = float(np.asarray(counts.sum(1)).mean())
    base = select_base_cells(counts, rng)
    gene_position = {gene: i for i, gene in enumerate(genes)}
    rows = []
    for number, target in enumerate(targets, 1):
        sample = counts[base].copy()
        sample.sort_indices()
        factors = 2.0 ** effects[target]
        factors[gene_position[target]] = KEEP_TARGET
        values = np.rint(sample.toarray()).astype(np.int64)
        depth = np.asarray(sample.sum(1)).ravel() / mean_depth
        down = np.where(factors < 1)[0]
        up = np.where(factors > 1)[0]
        # Random rounding reduces counts without biasing all fractions downward.
        expected = values[:, down] * factors[down]
        values[:, down] = np.floor(expected + rng.random(expected.shape)).astype(np.int64)
        # Mean-based additions can activate genes that were zero in an individual cell.
        values[:, up] = values[:, up] + rng.poisson(
            np.outer(depth, mean_counts[up] * (factors[up] - 1))
        )
        rows.append(sp.csr_matrix(values.astype(np.float32)))
        if number % 100 == 0:
            print(f"  {context}: {number}/{len(targets)} targets", flush=True)
    matrix = sp.vstack(rows, format="csr")
    obs = pd.DataFrame({"target_gene": np.repeat(targets, N_CELLS), "context": context})
    obs.index = [f"{context}_{i}" for i in range(len(obs))]
    print(f"{context}: {matrix.shape[0]} cells, nnz={matrix.nnz}", flush=True)
    return ad.AnnData(matrix, obs=obs, var=pd.DataFrame(index=genes))


def predict(controls, sources, output):
    controls, sources, output = Path(controls), Path(sources), Path(output)
    if output.exists() or output.with_suffix(".summary.json").exists():
        raise FileExistsError(f"Choose a new output path: {output}")
    genes, targets = read_panel(controls)
    effects, coverage = build_effects(sources, genes, targets)
    # One RNG continues through all targets and D, E, F. Do not reseed per context.
    rng = np.random.default_rng(SEED)
    blocks = [
        generate_context(controls / f"context_{c}.h5ad", c, genes, targets, effects, rng)
        for c in CONTEXTS
    ]
    result = ad.concat(blocks, merge="same")
    result.var_names = genes
    for column in ("target_gene", "context"):
        result.obs[column] = result.obs[column].astype("category")
    output.parent.mkdir(parents=True, exist_ok=True)
    result.write_h5ad(output)
    summary = {
        "method": "VCC 2026 final submission",
        "shape": list(result.shape),
        "seed": SEED,
        "cells_per_target_per_context": N_CELLS,
        "target_sources": coverage,
        "no_source_targets": [t for t in targets if not coverage[t]],
        "nnz_by_context": {c: int(b.X.nnz) for c, b in zip(CONTEXTS, blocks)},
    }
    output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2))
    print(f"Saved {output}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", required=True, type=Path, help="DEF bundle directory")
    parser.add_argument("--sources", required=True, type=Path, help="Frozen processed/ directory")
    parser.add_argument("--out", required=True, type=Path, help="New output .h5ad path")
    args = parser.parse_args()
    predict(args.controls, args.sources, args.out)
