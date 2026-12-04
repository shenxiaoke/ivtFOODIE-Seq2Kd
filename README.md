# ivtFOODIE & Seq2Kd Analysis Pipelines

Code accompanying the **ivtFOODIE** (*in vitro* FOOtprinting with DeamInasE) and **Seq2Kd** study. This repository provides end-to-end workflows from sequencing read processing and quantitative $K_d$ fitting to downstream Seq2Kd motif enrichment, GTEx eQTL association, and ClinVar variant pathogenicity analyses.

## Repository Structure

| Workflow | Purpose | Environment |
| --- | --- | --- |
| [1. Mapping](1-ivtFOODIE-mapping-pipeline/) | Process ivtFOODIE sequencing reads, deduplicate, and generate single-C conversion ratios. | `environment.yml` (Conda) |
| [2. Kd fitting](2-ivtFOODIE-fit-Kd-pipeline/) | Fit quantitative transcription factor binding affinities ($K_d$) from titration conversion ratios. | `requirements.txt` (pip) |
| [3. HT-SELEX](3-ivtFOODIE-HT-SELEX-pipeline/) | Analyze HT-SELEX reads and discover TF binding motifs. | `environment.yml` (Conda) |
| [4. Seq2Kd motif enrichment](4-ivtFOODIE-Seq2Kd-motif-enrichment/) | Predict TF binding on 200,000 GRCh38 cCRE windows and run STREME motif discovery. | `requirements.txt` (pip) |
| [5. Seq2Kd–eQTL](5-ivtFOODIE-Seq2Kd-eQTL/) | Relate predicted $\Delta \mathrm{p}K_d$ to GTEx v10 fine-mapped eQTL effects and TF overexpression data. | `requirements.txt` (pip) |
| [6. Seq2Kd–ClinVar](6-ivtFOODIE-Seq2Kd-ClinVar/) | Evaluate Seq2Kd coding and promoter variant predictions on ClinVar pathogenic vs. benign SNVs, alongside JASPAR, ProBound, ESM-2, and AlphaMissense. | `requirements.txt` (pip) |

Each workflow directory contains its own `README.md` detailing required inputs, configuration keys, execution order, and output locations. Modules `5` and `6` also include `ARTICLE_FIGURES.md` mapping scripts directly to manuscript figures.

## Model & Data Availability

- **Seq2Kd model & pre-trained weights (`seq2kd.pt`)**: Available at [luojunchen/Seq2Kd](https://github.com/luojunchen/Seq2Kd) (`checkpoints/seq2kd.pt`). Workflows `4`, `5`, and `6` use `seq2kd.pt` together with the model source and configuration from that repository.
- **Public reference datasets**: GRCh38 reference genome (`hg38.fa`), GENCODE v48 basic annotation, ENCODE GRCh38 cCREs, GTEx Analysis v10 eQTL releases, ClinVar (2025-06-23 VCF), JASPAR 2026 CORE vertebrate motifs, ESM-2 (`esm2_t33_650M_UR50D`), and AlphaMissense.

## System Requirements

- **OS**: Linux (tested on x86_64 HPC clusters with Slurm; local execution is also supported).
- **Hardware**: CPU cluster recommended for Snakemake pipelines (`1`–`3`); NVIDIA GPU with CUDA required for Seq2Kd and ESM-2 inference (`4`–`6`).
- **Configuration**: All example config files and Slurm scripts use placeholder paths (`/path/to/...`, `<GPU_PARTITION>`). Update them to match your local environment before running.

## Testing

Unit tests are provided for the downstream association workflows:

```bash
pytest 5-ivtFOODIE-Seq2Kd-eQTL/src/test_pipeline.py
pytest 6-ivtFOODIE-Seq2Kd-ClinVar/pipeline/test_pipeline.py 6-ivtFOODIE-Seq2Kd-ClinVar/pipeline/evolutionary/test_evolutionary.py
```

## License

This project is licensed under the [MIT License](LICENSE).

## Citation

If you use this code or data in your research, please cite the accompanying ivtFOODIE & Seq2Kd manuscript (citation details to be updated upon publication).
