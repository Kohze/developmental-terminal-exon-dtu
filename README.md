# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

Robin Gounder and Samuel Schmidt

[Current paper](preprint/article.pdf) · [LaTeX source](preprint/article.tex) · [Reproduction guide](preprint/README.md) · [Versioned release](https://github.com/Kohze/developmental-terminal-exon-dtu/releases/tag/preprint-v1)

The current manuscript, its figures and the additional analyses are in [preprint](preprint/). The release includes the print PDF, a ZIP of that directory and SHA-256 checksums. The release tag identifies the repository revision with the supporting study files. Please cite this version when using these analyses.

## Previous edition and supporting resources

The output directory preserves the earlier editions and underlying data. The instructions below apply to those files. Current build instructions are in [preprint](preprint/README.md).

[Previous short edition](output/manuscripts/Terminal_exon_DTU.pdf) · [Editable manuscript](output/manuscripts/Terminal_exon_DTU/manuscript.md) · [LaTeX source](output/manuscripts/Terminal_exon_DTU.tex)

Seventeen developmental transcript configurations separate an internal cassette from nested last-exon ends. The best-supported example, *G3bp2*, carries both splice routes at more than one end.

**Keywords** differential transcript usage, alternative splicing, alternative polyadenylation, long-read RNA sequencing, mouse development, G3bp2.

Main Figure 4 compares cortical inclusion across cell classes and separates all-barcode sampling from class-specific tag recovery. The paper package contains the archive checksums, barcode denominators and recount script.

Figure 1 compares pooled and file-stratified odds with exact coding sequences and the two end definitions. The [expanded edition](output/manuscripts/Terminal_exon_DTU_full.pdf) includes the complete screen and file-by-file evidence.

Figure 5 compares exact coding sequences in embryonic mouse cortex and ENCODE with support for the homologous 119-nt bypass in the human frontal cortex. One embryonic mouse record contains the 347-amino-acid coding sequence. The human bypass models have full-length support in 17 of 115 libraries.

In a separate adult wild-mouse dataset, 23 of 48 animals contributed a consensus transcript containing the 119-nt bypass. The [animal-level analysis](output/manuscripts/Terminal_exon_DTU/individual_recurrence.pdf) reports splice routes and terminal ends. The [expanded edition](output/manuscripts/Terminal_exon_DTU_full.pdf) includes the complete screen.

### Figures and data

[Supplementary figures](output/manuscripts/Terminal_exon_DTU/supplementary_figures.pdf) · [Supplementary tables](output/manuscripts/Terminal_exon_DTU/supplementary_tables.pdf) · [Source tables](output/manuscripts/Terminal_exon_DTU/source_data/) · [Methods and reproduction guide](output/manuscripts/Terminal_exon_DTU/README.md)

The [neural-tube counts and mouse and human exon match](output/manuscripts/Terminal_exon_DTU/README.md#development-of-the-99-nt-g3bp2-cassette) document the developmental change at both boundaries. The [per-animal and human donor analysis](output/manuscripts/Terminal_exon_DTU/README.md#individual-level-recurrence-and-peptide-evidence) can be rebuilt from the released extracts.

### Reproduce the principal sensitivity analysis

From the repository root, with Python, NumPy and pandas installed, run the following command. It reads the deposited measurements and writes the derived tables in the source-data directory.

```cmd
python -B output/manuscripts/Terminal_exon_DTU/code/reviewer_checks.py terminal
```

To typeset the main paper from its editable LaTeX source and deposited vector figures, run the following commands in Command Prompt from the repository root. This edition uses LuaLaTeX with Times New Roman or the TeX Gyre Termes fallback.

```cmd
cd /d "output/manuscripts/Terminal_exon_DTU"
lualatex -halt-on-error article.tex
lualatex -halt-on-error article.tex
```
