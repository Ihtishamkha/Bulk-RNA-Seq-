# Bulk RNA-seq Differential Expression Analysis (Yeast: Control vs Treatment)

This project performs a full bulk RNA-seq differential expression (DE) analysis pipeline, from raw sequencing reads to significant gene lists and visualizations. Quality control, alignment-free quantification, and gene-level summarization are done on Linux; differential expression testing and plotting are done in Python (PyDESeq2) on Google Colab.

**Design:** 6 samples — 3 Control vs 3 Treatment (SRA accessions: `SRR7287658`, `SRR7287659`, `SRR7287660` = Control; `SRR7287674`, `SRR7287675`, `SRR7287676` = Treatment)

---

## Pipeline overview

```
ENA (raw FASTQ)
    ↓
FastQC (quality control)
    ↓
Reference download (transcriptome FASTA + GTF)
    ↓
Salmon index
    ↓
Salmon quant (per sample) → quant.sf (transcript-level counts)
    ↓
tximport (R, gene-level summarization using tx2gene mapping)
    ↓
gene_counts.csv (genes × samples matrix)
    ↓
PyDESeq2 (Colab) → differential expression results
    ↓
Significant gene lists, PCA plot, volcano plot, CSV exports
```

---

## Requirements

**Linux / WSL side:**
- `fastqc`
- `salmon`
- R (≥ 4.x) with the `tximport` Bioconductor package
- `wget` / `curl` for downloading data

**Colab / Python side:**
- `pydeseq2`
- `pandas`, `numpy`, `matplotlib`, `scikit-learn`

---

## Step-by-step workflow

### 1. Download raw FASTQ files from ENA

Download the 6 samples (3 Control, 3 Treatment) as single-end FASTQ files from the European Nucleotide Archive (ENA), using the SRA accession numbers.

```bash
mkdir -p ~/bulkRNAseq_project/raw_fastq
cd ~/bulkRNAseq_project/raw_fastq

for SRR in SRR7287658 SRR7287659 SRR7287660 SRR7287674 SRR7287675 SRR7287676; do
    wget "https://ftp.sra.ebi.ac.uk/vol1/fastq/${SRR:0:6}/0${SRR: -2}/${SRR}/${SRR}.fastq.gz"
done
```
> ENA URL structure varies slightly depending on accession length — if a download fails, look up the exact FTP path for that accession on the [ENA browser](https://www.ebi.ac.uk/ena/browser/).

### 2. Quality control with FastQC

Run FastQC on each raw FASTQ file to check read quality, adapter contamination, and overrepresented sequences.

```bash
mkdir -p ~/bulkRNAseq_project/fastqc_reports
fastqc ~/bulkRNAseq_project/raw_fastq/*.fastq.gz -o ~/bulkRNAseq_project/fastqc_reports/
```

Inspect the resulting `.html` reports before proceeding. Trim/filter reads at this stage if quality issues are found (e.g. with `fastp` or `Trim Galore`).

### 3. Download reference transcriptome and annotation (GTF)

Download the yeast (*S. cerevisiae*) transcriptome FASTA and GTF annotation, e.g. from Ensembl.

```bash
mkdir -p ~/bulkRNAseq_project/genome
cd ~/bulkRNAseq_project/genome

# Transcriptome FASTA (cDNA)
wget https://ftp.ensembl.org/pub/release-116/fasta/saccharomyces_cerevisiae/cdna/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz

# GTF annotation
wget https://ftp.ensembl.org/pub/release-116/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.116.gtf.gz

gunzip *.gz
```

### 4. Build a transcript-to-gene (tx2gene) mapping

Extract a transcript ID → gene ID table from the GTF, needed later for gene-level summarization.

```bash
awk '$3 == "transcript"' Saccharomyces_cerevisiae.R64-1-1.XXX.gtf | \
    sed -E 's/.*transcript_id "([^"]+)".*gene_id "([^"]+)".*/\1\t\2/' \
    > tx2gene.tsv
```

Resulting file (`tx2gene.tsv`, no header, tab-separated):
```
YDL246C_mRNA    YDL246C
YDL243C_mRNA    YDL243C
YDR387C_mRNA    YDR387C
...
```

### 5. Build the Salmon index

```bash
salmon index \
    -t ~/bulkRNAseq_project/genome/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa \
    -i ~/bulkRNAseq_project/genome/salmon_index \
    -k 31
```

### 6. Quantify each sample with Salmon

Run Salmon in mapping-based mode for each sample against the index.

```bash
mkdir -p ~/bulkRNAseq_project/quant
cd ~/bulkRNAseq_project

for SRR in SRR7287658 SRR7287659 SRR7287660 SRR7287674 SRR7287675 SRR7287676; do
    salmon quant \
        -i genome/salmon_index \
        -l A \
        -r raw_fastq/${SRR}.fastq.gz \
        -p 4 \
        --validateMappings \
        -o quant/${SRR}
done
```

Each `quant/<SRR>/` folder will contain a `quant.sf` file with transcript-level counts (`Name`, `Length`, `EffectiveLength`, `TPM`, `NumReads`), plus a `lib_format_counts.json` diagnostic file (library strand/orientation QC — not used downstream).

### 7. Summarize to gene-level counts with tximport (R)

Transcript-level counts must be collapsed to gene-level counts before differential expression testing. This uses the `tx2gene.tsv` mapping built in Step 4.

```r
library(tximport)
setwd("/home/ihtisham/bulkRNAseq_project")

samples <- c("SRR7287658", "SRR7287659", "SRR7287660",
             "SRR7287674", "SRR7287675", "SRR7287676")

files <- file.path("quant", samples, "quant.sf")
names(files) <- samples

tx2gene <- read.delim("genome/tx2gene.tsv", header = FALSE)

txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = TRUE)

dim(txi$counts)   # genes x samples
head(txi$counts)

write.csv(txi$counts, "counts/gene_counts.csv")
saveRDS(txi, "counts/txi_object.rds")
```

Output: `counts/gene_counts.csv` — a **genes × samples** matrix (gene IDs as rows, sample accessions as columns, raw counts as values). This is the file that gets moved to Colab.

### 8. Move `gene_counts.csv` to Google Colab

Upload `gene_counts.csv` directly to the Colab session (`/content/`), e.g. via the Colab file upload panel, or Google Drive.

### 9. Differential expression with PyDESeq2 (Colab / Python)

**Load the gene-level counts matrix:**
```python
import pandas as pd

counts = pd.read_csv("/content/gene_counts.csv", index_col=0)
print("Matrix shape:", counts.shape)
```

**Define sample metadata (condition labels):**
```python
metadata = pd.DataFrame({
    "condition": ["Control", "Control", "Control",
                  "Treatment", "Treatment", "Treatment"]
}, index=["SRR7287658", "SRR7287659", "SRR7287660",
          "SRR7287674", "SRR7287675", "SRR7287676"])

print("Samples match:", counts.columns.equals(metadata.index))
```

**Build the DESeq2 dataset and run the model:**
```python
from pydeseq2.dds import DeseqDataSet

dds = DeseqDataSet(
    counts=counts.T.astype(int),   # samples as rows, genes as columns
    metadata=metadata,
    design="~condition",
    refit_cooks=True
)
dds.deseq2()
```

**Extract results (Treatment vs Control):**
```python
from pydeseq2.ds import DeseqStats

stat_res = DeseqStats(dds, contrast=["condition", "Treatment", "Control"])
stat_res.summary()

results = stat_res.results_df
```

### 10. Filter significant genes

```python
sig = results[
    (results["padj"] < 0.05) &
    (results["log2FoldChange"].abs() >= 1)
].sort_values("padj")

up = sig[sig["log2FoldChange"] > 0]
down = sig[sig["log2FoldChange"] < 0]

print("Significant genes:", len(sig))
print("Upregulated:", len(up))
print("Downregulated:", len(down))
```

Threshold used: adjusted p-value (`padj`) < 0.05 **and** |log2 fold change| ≥ 1 (i.e. at least 2-fold change in either direction).

### 11. QC and visualization

**PCA plot** (sample clustering check, using DESeq2-normalized, log2-transformed counts):
```python
import numpy as np
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt

norm_counts = pd.DataFrame(dds.layers["normed_counts"],
                            index=dds.obs_names, columns=dds.var_names)
log_counts = np.log2(norm_counts + 1)

pca = PCA(n_components=2)
pc = pca.fit_transform(log_counts)
# ... plot PC1 vs PC2, colored by condition
```

**Volcano plot** (log2FoldChange vs -log10 p-value, significant genes highlighted, top hits labeled).

### 12. Export final results

```python
results.to_csv("/content/DESeq2_Treatment_vs_Control.csv")
sig.to_csv("/content/Significant_DE_genes.csv")
```

---

## Output files

| File | Description |
|---|---|
| `fastqc_reports/*.html` | Per-sample raw read quality reports |
| `genome/tx2gene.tsv` | Transcript ID → gene ID mapping |
| `genome/salmon_index/` | Salmon index built from the transcriptome |
| `quant/<SRR>/quant.sf` | Per-sample transcript-level quantification (Salmon) |
| `counts/gene_counts.csv` | Gene-level counts matrix (genes × samples), from tximport |
| `DESeq2_Treatment_vs_Control.csv` | Full DE results for every gene (baseMean, log2FoldChange, pvalue, padj) |
| `Significant_DE_genes.csv` | Filtered significant genes only (padj < 0.05, \|log2FC\| ≥ 1) |
| PCA plot | Sample clustering / batch-effect check |
| Volcano plot | Visual summary of significant vs non-significant genes |

---

## Notes and known caveats

- This pipeline uses **single-end** reads (`salmon quant -r`, `-l A` for automatic library type detection).
- Gene-level summarization (Step 7) is required before DE testing — running DE directly on transcript-level `NumReads` (skipping tximport) mixes multiple isoforms of the same gene as separate features, which is not appropriate for standard gene-level DE analysis.
- `lib_format_counts.json` (generated per sample by Salmon) is a library-strand QC diagnostic file only — it contains no expression data and is not used in any downstream step.
- Organism reference used: *Saccharomyces cerevisiae* (yeast), based on systematic gene IDs (e.g. `YAL001C`) in the data.
