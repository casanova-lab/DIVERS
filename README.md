# DIVERS 
# Currently Under Update
# Expected Completion: Dec-18, 2026
Genome-wide detection of <ins>D</ins>eep <ins>I</ins>ntronic <ins>V</ins>ariants with <ins>E</ins>ffect on <ins>R</ins>ecursive <ins>S</ins>plicing

## Introduction
- Recursive splicing (RS) is a stepwise splicing mechanism that removes intronic sequences in smaller segments. Deep intronic variants that disrupt RS may lead to intronic insertions, potentially resulting in frameshifts, premature terminations, or other alterations of gene products, thereby contributing to human diseases and traits.

- DIVERS is a genome-wide, mechanism-oriented computational tool to systematically detect and interpret deep intronic variants that may affect RS. It integrates sequence architecture and biological evidence to characterize predicted RS-sites and annotate the potential molecular consequences: "RS_AGGT_loss", "RS_BP_loss", "RS_3SS_gain", "RS_5SS_gain", "RS_3SS_cryp", and "RS_5SS_cryp".

## News
- Dec 2026: Current DIVERS (version-1) was released, featuring an expanded RS-site reference and redesigned framework.
- Apr 2025: Initial DIVERS (version-0) was released.

## Usage 
Current version: version-1

### Reference datasets
Download the prebuilt `DIVERS_reference.sqlite` database from the [Releases page](https://github.com/casanova-lab/DIVERS/releases), and place it alongside `DIVERS.py` in the same folder.

### Command
```bash
python DIVERS.py --input DIVERS_sample_variants.vcf
python DIVERS.py --input DIVERS_sample_variants.vcf.gz
```

### File Format
**Input:** Variants in VCF format or tab-delimited text, with 5 mandatory tab-delimited fields (CHROM, POS, ID, REF, ALT).
  - GRCh38/hg38 genome assembly.
  - Accepts gzip-compressed input.
  - Multi-allelic records are processed allele by allele.
  - Additional input columns are retained and appended to the output.
  - Check the example: DIVERS_sample_variants.vcf

**Output:** DIVERS-detected variants will be output in CSV format, with the following annotations.
The output contains 29 standard fields, followed by any additional input columns.

| Field | Description |
|---|---|
| `CHR` | Chromosome |
| `POS` | Genomic position of the variant (1-based) |
| `ID` | Input variant identifier |
| `REF` | Reference allele |
| `ALT` | Alternative allele |
| `GENE` | Gene symbol |
| `RS_CONSEQ` | Predicted RS consequence(s), with potential insertion lengths where applicable |
| `ARCH_SCORE` | RS-site architecture score (0–9) |
| `EVID_SCORE` | RS-site evidence score (0–9) |
| `VAR_TYPE` | Variant type: SNV, insertion, or deletion |
| `STRAND` | Transcriptional strand (+/-) |
| `TRANSCRIPT` | Ensembl transcript ID |
| `IVS` | Rank of the intron within the transcript (e.g., IVS1, IVS2) |
| `IVS_LEN` | Intron length (nt) |
| `RS_ID` | Rank of the RS-site within the intron (e.g., RS1, RS2), or CRYP for a potential cryptic RS-site |
| `RS_TIER` | RS prediction tier (T1/T2) |
| `RS_CLASS` | RS-site classification (EI/NEI) |
| `BP_POS` | Genomic position of the predicted branchpoint A |
| `PPT_LEN` | Length of the polypyrimidine tract (nt) |
| `PPT_Y` | Pyrimidine content of the PPT (proportion, 0–1) |
| `RS_START` | Genomic start position of the essential RS motif (1-based) |
| `RS_END` | Genomic end position of the essential RS motif (inclusive) |
| `RNASEQ` | RNA-seq splice-junction evidence level (0–3) |
| `ECLIP` | Overlap with U2AF eCLIP peaks (Y/N) |
| `RNALM` | Support from RNA language model prediction (Y/N) |
| `PHYLOP` | Positive phyloP scores at all four essential RS nucleotides (Y/N) |
| `PHASTCONS` | Maximum phastCons score ≥ 0.5 within the BP–RS region (Y/N) |
| `RARE` | No population variant with allele frequency > 0.01% at the four essential RS nucleotides (Y/N) |
| `REPEAT` | Overlap with annotated repetitive genomic regions (Y/N) |

- A dot (`.`) denotes unavailable or non-applicable information.
- All other annotation fields from the input data (Note: for DIVERS-batch.py, all input VCFs must contain the same annotation fields)


## Reference
- ***Zhang P. et al.*** Genome-wide detection of human deep intronic variants that affect recursive splicing. 2026.

## Contact
> **Developer:** Peng Zhang, Ph.D.

> **Email:** Peng.Zhang@UTSouthwestern.edu

> **Laboratory:** Laboratory of Human Genetics of Infectious Diseases

> **Institution:** UT Southwestern Medical Center, Dallas, TX, USA
