# Breast cancer gene expression: paired tumour vs normal analysis (GSE15852)

A learning project in Python. It reanalyses a public microarray dataset from
NCBI GEO: 43 breast tumours, each with a paired normal tissue sample from the
same patient (86 samples, 22,283 probes).

This is a reanalysis for learning, not a new discovery.

## Pipeline

1. Load the expression table (probes x samples)
2. Quality checks (shape, missing values, value range)
3. log2 transform
4. Label each sample as Tumor or Normal and match it to its patient
5. Paired test on every probe (each patient compared with their own normal tissue)
6. Benjamini-Hochberg FDR correction across all probes
7. Keep probes with FDR < 0.05 and at least a 2-fold change
8. Volcano plot and results table

## Result

416 probes differ between tumour and normal tissue (FDR < 0.05, |log2FC| > 1).

![Volcano plot](gene%20expression%20result.png)


## Run it

```
pip install -r requirements.txt
python analysis.py
```

The script downloads `GSE15852_series_matrix.txt.gz` from GEO on first run
(or uses a local copy in the same folder) and writes `results/volcano.png`
and `results/results_GSE15852.csv`.

## Limitations

- p-values use a normal approximation to the t distribution (close to exact
  with 43 pairs). A SciPy paired t-test would give exact values.
- Rows are probes, not genes. Several probes can map to one gene. Mapping to
  gene symbols with the GPL96 annotation is the next step.
- Public data, single study, no independent validation.

## Data

GEO accession GSE15852: expression data from human breast tumours and their
paired normal tissues.
