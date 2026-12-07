# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

Robin Gounder¹, Samuel Schmidt¹˒²  
¹Vaionex Corporation  
²Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
7 December 2026

[Read the paper](output/manuscripts/Terminal_exon_DTU/article.pdf) · [Editable manuscript](output/manuscripts/Terminal_exon_DTU/manuscript.md) · [LaTeX source](output/manuscripts/Terminal_exon_DTU/article.tex)

Seventeen developmental transcript configurations separate an internal cassette from nested last-exon ends. The best-supported example, *G3bp2*, carries both splice routes at more than one end.

**Keywords** differential transcript usage, alternative splicing, alternative polyadenylation, long-read RNA sequencing, mouse development, G3bp2.

## Figures and data

[Supplementary figures](output/manuscripts/Terminal_exon_DTU/supplementary_figures.pdf) · [Supplementary tables](output/manuscripts/Terminal_exon_DTU/supplementary_tables.pdf) · [Source tables](output/manuscripts/Terminal_exon_DTU/source_data/) · [Methods and reproduction guide](output/manuscripts/Terminal_exon_DTU/README.md)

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
