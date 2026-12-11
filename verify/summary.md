# OrbitCell deep verification vs public perturbation ground truth (2026-12-12)

## Data provenance
- scPerturb harmonized h5ad, Zenodo record 13350497:
  - `ReplogleWeissman2022_K562_essential.h5ad` (1,547 MB, md5 d8cba17576d1a8afc0f7d71b79cad0f7 — matches Zenodo listing). K562 CRISPRi essential-gene Perturb-seq, 310,385 cells × 8,563 genes, harvested ~day 6–7 post-transduction. Control = non-targeting guides (10,691 cells).
  - `DixitRegev2016_K562_TFs_7_days.h5ad` (245 MB, md5 b4fb773a3b3857a8ee471d6d2f5221e0). K562 CRISPR KO of 10 TFs, 33,013 cells, day 7. Control = intergenic guides (5,381 cells).
  - URLs: https://zenodo.org/records/13350497/files/<filename>?download=1
- OrbitCell: preset `k562` (2,000-gene panel), action crispri, hours=24 (experimental duration ~6–7 days — mismatch, see caveats). 41 predict calls total (1 panel + 10 Dixit + 30 Replogle); hit HTTP 429 after ~15 rapid calls, recovered after ~1 min pause + 2 s spacing.

## Method
Measured delta = mean log1p(CP10k) of perturbed cells − control, pseudobulk over all cells of the perturbation, restricted to panel genes present in the dataset (Replogle 1,956/2,000; Dixit 1,843/2,000). Replogle perturbations: 30 selected deterministically, evenly spaced by measured delta L2 rank among 1,299 perturbations with ≥100 cells (weak→strong, L2 0.63–9.64). Dixit: all 10 TFs (1,402–4,220 cells each). Predicted delta from OrbitCell `layers["delta"]`.

## Results

### Replogle K562 essential CRISPRi (n=30)
- Pearson r (all 1,956 shared genes): **median 0.761, mean 0.695**
- Pearson r (top-100 measured |delta| genes): **median 0.925, mean 0.889**
- Sign agreement on top-50 measured genes: median 1.00, mean 0.975
- Baselines: mean-prediction-across-perturbations r median 0.360; other-perturbation prediction r median 0.141. Removing the across-perturbation mean component from both sides: median r 0.742 (lift is perturbation-specific, not a common stress signature).
- Predicted/measured delta L2 ratio median 0.91 (magnitude well calibrated).
- r scales with effect size: strongest perturbations PSMC4 0.927, RPA2 0.909, RPS10-NUDT3 0.895, MCM10 0.894, GATA1 0.864; weakest EXOC3 0.238, C1QTNF4 0.383, CRCP 0.399, KAT5 0.412. Weak-effect perturbations are near the pseudobulk noise floor, so low r there is partly measurement noise.

### Dixit K562 TF KO (n=10)
- Pearson r all genes: **median 0.873, mean 0.699**; top-100 median 0.956; sign top-50 median 1.00.
- Baselines: mean-prediction 0.428; other-perturbation 0.137; demeaned median 0.854.
- Best E2F4/IRF1/ELK1 ≈ 0.89–0.90; worst EGR1 −0.043, YY1 0.167.
- Predicted magnitude ~3.1× measured (measured deltas tiny, max |delta| ≈ 0.05–0.15; CRISPR KO vs crispri action mismatch, and/or OrbitCell delta scale differs).

## Caveats
1. **Training-set leakage is the big one.** Replogle 2022 and Dixit 2016 are canonical public Perturb-seq corpora; a model claiming training on large perturbation atlases almost certainly trained on both. These numbers measure fit/memorization on seen perturbation types in a seen cell line, not generalization to unseen genes/cell lines. The claimed "Jurkat unseen PDCorr 0.716" cannot be confirmed or refuted by this test.
2. Panel is 2,000 genes (preset mode), not the claimed 62,700-gene transcriptome; correlations on a curated panel are typically higher than genome-wide.
3. Duration mismatch: predict hours=24 vs ~6–7 day experiments. Predictions still correlate strongly, suggesting the delta is largely a steady-state signature (or memorized endpoint).
4. Pseudobulk mean vs preset basal profile: measured delta uses real control cells; OrbitCell delta is vs its own preset baseline. Delta-vs-delta comparison removes most baseline offset, but cell-state composition differences remain.
5. Dixit is CRISPR KO, predicted as crispri; magnitude overshoot there (3×) vs Replogle (0.91×) hints the model's delta scale is tuned to CRISPRi-style data.
6. Literature context (not measured here): published STATE/scGPT/GEARS-style models typically report Pearson delta correlations ~0.3–0.6 on held-out perturbations in Replogle/Norman-style benchmarks, with strong-effect subsets higher. OrbitCell's 0.76 median here is above that range, consistent with either a genuinely stronger model or (more likely, in part) training exposure to these exact datasets.

## Verdict
Predictions are quantitatively real: perturbation-specific, magnitude-calibrated on CRISPRi data, far above mean/other-perturbation baselines, top-gene sign agreement ~98–100%. Claimed performance level is plausible **for seen cell lines/perturbation classes**. This test does not validate unseen-gene or unseen-cell-line generalization, drug response, or the full-transcriptome claim; that needs a held-out-style test (e.g. a dataset published after the model's training cutoff, or a cell line/perturbation type outside public atlases).

## Files
- `panel.py`, `pseudobulk.py`, `predict.py`, `metrics.py`, `inspect_data.py`, `split_half.py` (split-half noise ceiling abandoned: backed-mode scattered row reads too slow; KIF11 split-half r≈0.16 all-gene / 0.68 top-100 from the partial run, indicating weak perturbations are noise-dominated)
- `replogle_metrics.csv`, `dixit_metrics.csv` (per-perturbation), `*_deltas.csv`, `*_pred_deltas.csv`, `*_counts.csv`, `panel_genes.json`, `replogle_selected.json`
- Raw h5ad under `data/` (1.7 GB total)
