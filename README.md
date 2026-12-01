# VCC 2026: Perturbation Transfer

Final submission by **YaoLi's cell** to the [2026 Virtual Cell Challenge](https://arcinstitute.org/news/virtual-cell-challenge-2026), hosted by Arc Institute. We predict how gene expression changes after a gene is suppressed, using responses measured in public experiments and unperturbed cells from the new cell contexts.

Our submission achieved an **overall score of 0.1224**, ranking **348 out of 806 teams** on the [final leaderboard](https://virtualcellchallenge.org/leaderboard).

## Authors and contributions

- Zehao Li: Data preparation and methodological discussions.
- [Manyi Yao](https://gyeow.github.io/): Algorithm design and implementation.

## Method

The final algorithm is contained in [`predict.py`](predict.py).

1. Estimate gene expression responses from public K562, H1, HCT116 and HEK293T experiments. Average log2 fold changes, weighted by knockdown strength, using measured genes and experiments with at least 50% target reduction.
2. Select 400 representative control cells for each final context (D, E and F), choosing the closest match to its overall expression profile from 300 candidate sets.
3. Apply the same estimated response to each context's own controls. Randomly round count decreases and use Poisson additions for increases, scaled by the context's average expression and each cell's total count.
4. Reduce the target gene to 15% of its starting count. If no usable reference exists, change only the target gene.

The method runs on CPU, with fixed parameters and random seed 0.

## Data sources

- **K562:** Replogle, J. M., Saunders, R. A., Pogson, A. N., et al. (2022). *Mapping information-rich genotype-phenotype landscapes with genome-scale Perturb-seq*. Cell. [Paper](https://doi.org/10.1016/j.cell.2022.05.013) · [Data](https://plus.figshare.com/articles/dataset/_Mapping_information-rich_genotype-phenotype_landscapes_with_genome-scale_Perturb-seq_Replogle_et_al_2022_processed_Perturb-seq_datasets/20029387).
- **H1:** Arc Institute (2025). *Virtual Cell Challenge 2025 perturbation dataset*. [Dataset description](https://arcinstitute.org/tools/virtualcellatlas) · [Data access](https://github.com/ArcInstitute/arc-virtual-cell-atlas).
- **HCT116 and HEK293T:** Huang, A. C., Hsieh, T.-H. S., Zhu, J., et al. (2025). *X-Atlas/Orion: Genome-wide Perturb-seq Datasets via a Scalable Fix-Cryopreserve Platform for Training Dose-Dependent Biological Foundation Models*. bioRxiv. [Paper](https://doi.org/10.1101/2025.06.11.659105) · [Data](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion).

## Run

Use Python 3.11 and prepared input data. The full prediction used about 40 GiB of RAM in our run.

```bash
python -m pip install -r requirements.txt

python predict.py \
  --controls data/controls \
  --sources data/processed \
  --out outputs/prediction.h5ad
```

Output: **360,000 cells × 18,533 genes**, with raw integer-valued counts: 400 cells per target, 300 targets, three contexts. A `.summary.json` records source coverage.

<details>
<summary>Input file formats</summary>

Data and raw-data preprocessing are not included. The script expects prepared perturbation summaries and the official final control bundle.

- `data/controls/`: `context_D.h5ad`, `context_E.h5ad`, `context_F.h5ad`, `gene_names.csv` and `pert_counts.csv` from the official final bundle. Keep the CSV headers.
- `data/processed/`: the four source prefixes below. Each needs a `_pseudobulk.h5ad` file and a `_perturbation_summary.csv` file.

| Source prefix | Expression data used |
| --- | --- |
| `replogle_nadig/K562_gwps` | `mean_cp10k` layer, including a non-targeting control row |
| `vcc2025_h1/H1` | Summed raw counts in `X`, including a non-targeting control row |
| `xatlas_orion/HCT116` | `lfc_vs_ntc` or `log2fc_vs_ntc` layer |
| `xatlas_orion/HEK293T` | `lfc_vs_ntc` or `log2fc_vs_ntc` layer |

Source matrices need matching gene order, `obs.target_gene` and boolean `var.measured`. Their CSVs need `target_gene` and `kd_frac` (the fraction reduced). Fold-change layers store log2 responses relative to controls.

Keep input files, target order and dependency versions fixed to reproduce the counts.

</details>
