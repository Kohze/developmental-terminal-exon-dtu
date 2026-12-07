# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

[Article](article.pdf) · [Supplementary figures](supplementary_figures.pdf) · [Supplementary tables](supplementary_tables.pdf) · [Editable manuscript](manuscript.md) · [LaTeX source](article.tex)

A structural analysis of a defined developmental transcript-switch catalogue with site-annotated cortical molecules, independently scanned alignments and transcript-reference comparisons.

## Data and provenance

configurations.tsv defines the 17 primary configurations. adjacent_stage_changes.tsv records bulk comparisons. visual_cortex_molecules.tsv and encode_phased_reads.tsv preserve evidence by library. G3bp2_stratified_sensitivity.tsv contains the experiment-omission results. Figure 2 uses [qualifying cortical molecules](source_data/visual_cortex_molecules.tsv). Figure 4 pairs [threshold totals](source_data/phased_support_summary.tsv) with the [17-by-12 file-level depth assessment](source_data/phasing_margin_sensitivity.tsv). The machine-readable source tables are in [source_data](source_data). The manuscript bibliography is also deposited in [publications.tsv](source_data/publications.tsv). [Figure captions](figures.tsv) give the measurement unit for each panel. The vector PDF and SVG files use the figure names in that index.

## Reproduction within the project

Run Python from the F:/phdData2 project root or an equivalent project checkout. The study-specific analyses in code use the reference assembly, catalogue, input manifests or archives under analysis/tissue_switches as described in their source. The raw input locations and accession identifiers are given in the manuscript or deposited manifests. Analysis scripts in dependency order are bulk_tissue_sensitivity.py, cortex_molecules.py, encode_long_reads.py, complete_annotation.py, G3bp2_refseq.py, library_dependence.py, support_thresholds.py, g3bp2_endpoints.py, polyasite_evidence.py.

To rebuild the figures and appendix from the deposited measurements, use the commands below from the project root.

```powershell
python -B output/manuscripts/Terminal_exon_DTU/code/measurement_analysis.py terminal
python -B output/manuscripts/Terminal_exon_DTU/code/reviewer_checks.py terminal
python -B output/manuscripts/Terminal_exon_DTU/code/print_artwork.py terminal
python -B output/manuscripts/Terminal_exon_DTU/code/measurement_figures.py terminal
python -B output/manuscripts/Terminal_exon_DTU/code/diagnostic_atlas.py Terminal_exon_DTU
python -B output/manuscripts/Terminal_exon_DTU/code/appendices.py Terminal_exon_DTU
python -B output/manuscripts/Terminal_exon_DTU/code/render_article.py Terminal_exon_DTU
```

measurement_analysis.py rebuilds the five-study measurement audits when invoked without an argument. For this paper, the command above uses only its deposited tables. Brain-specific coding and flank analyses have their own scripts. The terminal-end BAM parser and PolyASite comparison preserve individual continuous end coordinates and atlas intervals. [Source tables and figure specifications](source_data/measurement_figure_sources.tsv) identify the files underlying each new panel. The main figures are editable 183-mm vector PDFs and SVGs.

The Python layout tools use pandas, NumPy, matplotlib, markdown, Beautiful Soup and tabulate. The article uses Times New Roman with TeX Gyre Termes as its fallback. The supplementary tables use Cambria and Calibri. Both TeX sources and vector figures are included. The appendix reports the specimen and event subsets discussed in the text. Electronic tables retain their full precision.

SHA256SUMS.txt inventories the delivered files relative to this directory.
