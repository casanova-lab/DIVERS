# DIVERS 
# Currently Under Update
# Expected Completion: Dec-18, 2026
Genome-wide detection of <ins>D</ins>eep <ins>I</ins>ntronic <ins>V</ins>ariants with <ins>E</ins>ffect on <ins>R</ins>ecursive <ins>S</ins>plicing

## Introduction
- Recursive splicing (RS) is a stepwise splicing mechanism that removes intronic sequences in smaller segments. Deep intronic variants that disrupt RS may lead to intronic insertions, potentially resulting in frameshifts, premature terminations, or other alterations of gene products, thereby contributing to human diseases and traits.

- DIVERS is a genome-wide, mechanism-oriented computational tool to systematically detect and interpret deep intronic variants that may affect RS. It integrates sequence architecture and biological evidence to characterize predicted RS-sites and annotate the potential molecular consequences: "RS_AGGT_loss", "RS_BP_loss", "RS_3SS_gain", "RS_5SS_gain", "RS_3SS_cryp", and "RS_5SS_cryp".

## News
- Dec 2026: The current DIVERS v1.0 was released, featuring an expanded RS-site reference and redesigned framework.
- Apr 2025: The initial DIVERS v0.0 was released.

## Usage
DIVERS requires Python 3 and uses only standard-library modules, with no third-party package dependencies.
### Reference datasets
Download the prebuilt `DIVERS_reference.sqlite` database from the [Releases page](https://github.com/casanova-lab/DIVERS/releases), and place it alongside `DIVERS.py` in the same folder.

### Command
```bash
python DIVERS.py --input DIVERS_sample_variants.vcf
python DIVERS.py --input DIVERS_sample_variants.vcf.gz
```

### Input
Variants in VCF or tab-delimited text format, with 5 mandatory tab-delimited fields (CHROM, POS, ID, REF, ALT).
- GRCh38/hg38 genome assembly.
- Accepts gzip-compressed input.
- The ID column is required but may contain `.` if unavailable.
- Multi-allelic records are processed allele by allele.
- Additional input columns are retained and appended to the output.
- Check the example: DIVERS_sample_variants.vcf

### Output
DIVERS generates a tab-delimited annotation file with 29 standard output fields, and a log file. Both output filenames include a timestamp `MMDDHHMM` (month, day, hour, minute). 

| Field | Description |
|---|---|
| `CHR` | Chromosome |
| `POS` | Genomic position of the variant |
| `ID` | Input variant identifier (. if unavailable) |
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
| `RS_ID` | Rank of the RS-site within the intron (e.g., RS1, RS2), or CRYP |
| `RS_TIER` | RS prediction tier (T1/T2) |
| `RS_CLASS` | RS-site classification (EI/NEI) |
| `BP_POS` | Genomic position of the predicted branchpoint |
| `PPT_LEN` | Length of the polypyrimidine tract (nt) |
| `PPT_Y` | Pyrimidine content of the PPT (0–1) |
| `RS_START` | Genomic start position of the essential RS motif |
| `RS_END` | Genomic end position of the essential RS motif |
| `RNASEQ` | RNA-seq splice-junction evidence level (0–3) |
| `ECLIP` | Overlap with U2AF eCLIP peaks (Y/N) |
| `RNALM` | Support from RNA language model prediction (Y/N) |
| `PHYLOP` | Positive phyloP scores at all four essential RS nucleotides (Y/N) |
| `PHASTCONS` | Mean phastCons score ≥ 0.5 for the BP–RS region (Y/N) |
| `RARE` | No population variant with MAF > 0.01% at four essential RS nucleotides (Y/N) |
| `REPEAT` | Overlap with annotated repetitive genomic regions (Y/N) |

- A single variant may have multiple annotations if it affects multiple RS-sites or transcripts.
- Output contains 29 standard fields, followed by any additional columns provided in the input file.
- Unavailable annotation values are represented by `.`.

## Interpretation of DIVERS predictions

### RS-variant types

| RS consequence | Predicted molecular mechanism |
|---|---|
| `RS_AGGT_loss` | Disruption of the essential AGGT motif of an existing RS-site |
| `RS_BP_loss` | Disruption of the branchpoint of an existing RS-site |
| `RS_3SS_gain` | Gain of an upstream 3′ splice site of an existing RS-site |
| `RS_5SS_gain` | Gain of a downstream 5′ splice site of an existing RS-site |
| `RS_3SS_cryp` | Creation of a cryptic RS-site with a qualifying upstream 3′ splice site |
| `RS_5SS_cryp` | Creation of a cryptic RS-site with a qualifying downstream 5′ splice site |

- Numerical values following a colon indicate predicted intronic insertion lengths in nucleotides.
- A `^` denotes a strong splice site.
- Multiple candidate lengths are separated by underscores.
- Cryptic 3′SS and 5′SS consequences may be joined by `|` in the same row.

Examples (illustrative):

| Annotation | Interpretation |
|---|---|
| `RS_5SS_gain:48^` | Potential 48-nt intronic insertion with a strong gained 5′SS |
| `RS_3SS_gain:15_28^` | Potential 15- or 28-nt insertion, where the 28-nt one is a strong splice site |
| `RS_3SS_cryp:25` | Potential 25-nt insertion from a cryptic RS-site and its upstream 3′SS |

### RS prediction tiers and classes

- **T1:** Primary RS-sites identified using more stringent prediction criteria.
- **T2:** Additional RS-sites identified using less stringent criteria.
- **EI (exclusively intronic):** RS-sites that do not overlap annotated exons or splice sites of alternative transcripts.
- **NEI (non-exclusively intronic):** RS-sites that overlap annotated exons and/or splice sites of alternative transcripts.

### RS-site scoring

- **ARCH_SCORE (0–9)** characterizes intrinsic RS-site architecture based on the prediction tier, branchpoint motif, PPT pyrimidine content, and splice-site strengths of the RS-associated 3′SS and RS-reconstituted 5′SS.
- **EVID_SCORE (0–9)** integrates RNA-seq splice-junction evidence, U2AF eCLIP overlap, RNA language model predictions, evolutionary conservation, and human population rarity.
- Potential mutation-created cryptic RS-sites receive fixed architecture and evidence scores of 1 each; these values are conventions rather than independently calculated scores.
- ARCH_SCORE and EVID_SCORE are RS-site scores, not pathogenicity scores.
- Variants affecting RS-sites with higher scores are more likely to have functional consequences on recursive splicing and can therefore be prioritized for further investigation.

## Reference
- ***Zhang P. et al.*** Genome-wide detection of human deep intronic variants that affect recursive splicing. 2026.

## License

DIVERS is distributed under the Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0).
See [LICENSE](LICENSE) for details.

## Contact
> **Developer:** Peng Zhang, Ph.D.

> **Email:** Peng.Zhang@UTSouthwestern.edu

> **Laboratory:** Laboratory of Human Genetics of Infectious Diseases

> **Institution:** UT Southwestern Medical Center, Dallas, TX, USA
