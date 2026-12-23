# Immunogenomics and Variant Analysis

A lightweight AI-assisted demonstration of diploid biallelic genotype QC, alternate allele frequencies, supplied annotation integration and individual-level carrier association. All included genotypes, sample IDs and annotations are fictional. This is not original publication code, HLA typing software, clinical interpretation or a validated disease association study.

## Research context

Related research: [HLA-DQB1-mediated B cell-epithelial crosstalk drives EBV-associated inflammation in Hunner-type interstitial cystitis](https://doi.org/10.1016/j.omtn.2025.102783). The demonstration does not reproduce that study or use its variants or patient data.

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python examples/generate_synthetic.py
python src/variants.py --genotypes examples/synthetic_genotypes.csv --metadata examples/synthetic_metadata.csv --annotations examples/synthetic_annotations.csv --out results/synthetic_demo --synthetic
```

![Synthetic analysis preview](results/synthetic_demo/preview.png)

## Inputs and outputs

Genotypes: one row per independent individual, sample_id then variant columns with 0/1/2 alternate allele dosage or blank. Metadata: sample_id and group (A or B). Annotations: variant_id, gene, annotation; these are supplied labels, not database-derived annotations. Outputs: variant_qc.csv, allele_frequencies.csv, carrier_associations.csv, summary.csv and preview.png.

See [methods and limitations](docs/METHODS.md). No software license has yet been selected.
