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
**Input:** Variants in VCF or tab-delimited text format, with 5 mandatory tab-delimited fields (CHROM, POS, ID, REF, ALT).
  - GRCh38/hg38 genome assembly.
  - Accepts gzip-compressed input.
  - Multi-allelic records are processed allele by allele.
  - Additional input columns are retained and appended to the output.
  - Check the example: DIVERS_sample_variants.vcf

**Output:** The output contains 29 standard fields, followed by any additional input columns, in tab-delimited text format.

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

## Interpretation of DIVERS predictions

### RS-variant types

| RS consequence | Predicted molecular mechanism |
|---|---|
| `RS_AGGT_loss` | Disruption of the essential AGGT motif of an existing RS-site |
| `RS_BP_loss` | Disruption of the branchpoint associated with an existing RS-site |
| `RS_3SS_gain` | Gain of an upstream 3′ splice site associated with an existing RS-site |
| `RS_5SS_gain` | Gain of a downstream 5′ splice site associated with an existing RS-site |
| `RS_3SS_cryp` | Creation of a cryptic RS-site with a qualifying upstream 3′ splice site |
| `RS_5SS_cryp` | Creation of a cryptic RS-site with a qualifying downstream 5′ splice site |

Numerical values following a colon indicate predicted intronic insertion lengths in nucleotides. A caret (`^`) denotes a strong splice site according to the corresponding DIVERS prediction criteria. Multiple candidate lengths are separated by underscores; cryptic 3′SS and 5′SS consequences may be joined by `|` in the same row.

<!-- Verify capitalization of cryptic consequence labels against the final release script: a previously reviewed implementation emitted RS_3ss_cryp and RS_5ss_cryp, whereas the manuscript uses RS_3SS_cryp and RS_5SS_cryp. -->

Examples (illustrative):

| Annotation | Interpretation |
|---|---|
| `RS_AGGT_loss` | Disruption of an existing RS motif; no specific insertion length is predicted |
| `RS_5SS_gain:48^` | Potential 48-nt intronic insertion involving a strong gained 5′SS |
| `RS_3SS_gain:15_28^` | Potential 15- or 28-nt insertion, with the latter involving a strong splice site |
| `RS_3SS_cryp:25` | Potential 25-nt insertion associated with a mutation-created cryptic RS-site and upstream 3′SS |

### RS prediction tiers and classes

- **T1:** RS-sites identified using more stringent prediction criteria.
- **T2:** Additional RS-sites identified using less stringent criteria.
- **EI (exclusively intronic):** RS-sites that do not overlap annotated exons or splice sites of alternative (REST) transcripts.
- **NEI (non-exclusively intronic):** RS-sites that overlap annotated exons and/or splice sites of alternative (REST) transcripts.

### RS-site scoring

**ARCH_SCORE (0–9)** characterizes intrinsic RS-site architecture based on the prediction tier, branchpoint motif, PPT pyrimidine content, and splice-site strengths of the RS-associated 3′SS and reconstituted 5′SS.

**EVID_SCORE (0–9)** integrates RNA-seq splice-junction evidence, U2AF eCLIP overlap, RNA language model predictions, evolutionary conservation, and human population rarity.

Potential mutation-created cryptic RS-sites receive fixed architecture and evidence scores of 1 each; these values are conventions rather than independently calculated scores.

The scores characterize RS-sites and should not be interpreted as calibrated probabilities of variant pathogenicity.

### RNA-seq evidence levels

| RNASEQ | Description |
|---|---|
| 0 | No detectable supporting splice junction |
| 1 | One data source, one sample, one read |
| 2 | One data source, at least two samples and two reads |
| 3 | At least two data sources, two samples, and two reads |

## Reference
- ***Zhang P. et al.*** Genome-wide detection of human deep intronic variants that affect recursive splicing. 2026.

## Contact
> **Developer:** Peng Zhang, Ph.D.

> **Email:** Peng.Zhang@UTSouthwestern.edu

> **Laboratory:** Laboratory of Human Genetics of Infectious Diseases

> **Institution:** UT Southwestern Medical Center, Dallas, TX, USA
