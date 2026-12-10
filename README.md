# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

Robin Gounder¹, Samuel Schmidt¹˒²  
¹Vaionex Corporation  
²Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
10 December 2026

[Read the paper](output/manuscripts/Terminal_exon_DTU/article.pdf) · [Editable manuscript](output/manuscripts/Terminal_exon_DTU/manuscript.md) · [LaTeX source](output/manuscripts/Terminal_exon_DTU/article.tex)

Seventeen developmental transcript configurations separate an internal cassette from nested last-exon ends. The best-supported example, *G3bp2*, carries both splice routes at more than one end.

**Keywords** differential transcript usage, alternative splicing, alternative polyadenylation, long-read RNA sequencing, mouse development, G3bp2.

Main Figure 4 compares cortical inclusion across cell classes and separates all-barcode sampling from class-specific tag recovery. The paper package contains the archive checksums, barcode denominators and recount script.

Figure 1 compares pooled and file-stratified odds with exact coding sequences and the two end definitions. The [expanded edition](output/manuscripts/Terminal_exon_DTU/expanded.pdf) includes the complete screen and file-by-file evidence.

Figure 5 compares exact coding sequences in embryonic mouse cortex and ENCODE with support for the homologous 119-nt bypass in the human frontal cortex. One embryonic mouse record contains the 347-amino-acid coding sequence. The human bypass models have full-length support in 17 of 115 libraries.

In a separate adult wild-mouse dataset, 23 of 48 animals contributed a consensus transcript containing the 119-nt bypass. The [animal-level analysis](output/manuscripts/Terminal_exon_DTU/individual_recurrence.pdf) reports splice routes and terminal ends. The [expanded edition](output/manuscripts/Terminal_exon_DTU/expanded.pdf) includes the complete screen.

## Figures and data

[Supplementary figures](output/manuscripts/Terminal_exon_DTU/supplementary_figures.pdf) · [Supplementary tables](output/manuscripts/Terminal_exon_DTU/supplementary_tables.pdf) · [Source tables](output/manuscripts/Terminal_exon_DTU/source_data/) · [Methods and reproduction guide](output/manuscripts/Terminal_exon_DTU/README.md)

The [neural-tube counts and mouse and human exon match](output/manuscripts/Terminal_exon_DTU/README.md#development-of-the-99-nt-g3bp2-cassette) document the developmental change at both boundaries. The [per-animal and human donor analysis](output/manuscripts/Terminal_exon_DTU/README.md#individual-level-recurrence-and-peptide-evidence) can be rebuilt from the released extracts.

## Reproduce the principal sensitivity analysis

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
