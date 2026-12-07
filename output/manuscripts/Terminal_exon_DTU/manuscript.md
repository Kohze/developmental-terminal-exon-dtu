# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

<span class="authors"><span class="name">Robin Gounder</span><sup>1</sup>, <span class="name">Samuel Schmidt</span><sup>1,2</sup></span>  
<sup>1</sup>Vaionex Corporation · <sup>2</sup>Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
7 December 2026

## Abstract

Annotated transcripts can differ at an internal cassette and at the end of the last exon. A developmental change in estimated transcript usage therefore leaves two distinct questions. Which feature follows the estimated change across tissues? Which combinations occur on individual RNAs? We screened 224 cassette contexts with direct junction support. Among 137 exact event–transcript-pair configurations, 17 combined an internal splice difference with two nested last-exon ends separated by at least 500 nt. Terminal coverage tracked developmental transcript estimates closely at some loci and weakly at others. Across eight visual-cortex libraries, both internal routes occurred at the same proximal end in every one of six configurations with qualifying molecules. Independently, 12 ENCODE long-read alignment files supported all four combinations in six primary configurations when pooled. For *G3bp2*, all four occurred in each of the 12 files and ten files contained at least five reads per combination. Only 16 of 204 configuration–file pairs had enough observations at both ends and on both splice routes to accommodate five reads in every combination. Ten met that threshold, all at *G3bp2*. Curated RefSeq transcripts independently documented both distal routes. The odds ratio for inclusion at the distal versus proximal aligned end was 0.50 after pooling reads and 0.91 after stratification by file. A change in tissue composition accounted for −11.54 points of the −12.88-point pooled end difference. End-resolved recounting identified 335 reads at a third processing region supported by nine bulk 3′-end protocols. Both splice routes occurred there in 11 of 12 files. A pair of transcript models therefore captures only part of the end and splice diversity at this locus.

**Keywords** <span class="keywords">differential transcript usage, alternative splicing, alternative polyadenylation, long-read RNA sequencing, mouse development, G3bp2</span>.

## Introduction

An annotated transcript is a joint model of its start, internal junction chain and end. Models that differ in two features can exchange rank even when the features vary independently in cells. A short read spanning a cassette boundary supplies direct information about local splicing. A short read in the extended region of a terminal exon supplies information about transcription beyond a proximal end. Neither read phases the features on the same RNA. Long reads can phase them, provided that each molecule spans the cassette, the shared last-exon boundary and the end under study.

The ENCODE4 long-read study represented each transcript by its start, internal junction chain and end. Kennedy and colleagues had already cloned the two mouse and human G3BP2 splice isoforms and described tissue-specific protein expression. The 99-nt mouse cassette examined here corresponds in length to their 33-amino-acid difference. [ENCODE4 transcript triplets](https://pmc.ncbi.nlm.nih.gov/articles/PMC10245583/) · [Kennedy et al.](https://pubmed.ncbi.nlm.nih.gov/11746526/) *Bcl11b* also has independent developmental evidence for alternative 3′-end usage. We ask a narrower question within a defined mouse developmental catalogue. How frequently do selected transcript pairs conflate an internal cassette with nested ends, and how well do the corresponding signals agree in bulk and on individual RNAs? The evaluated denominator comprises junction-supported, annotation-resolved exchanges. It cannot provide a prevalence estimate for all expressed mouse genes. [Developmental mouse brain isoforms](https://doi.org/10.1038/s41593-024-01616-4) · [Experimental work on Bcl11b](https://elifesciences.org/articles/55199)

| Evidence | Unit | Information used |
|---|---|---|
| Developmental switch catalogue | Unique event and unordered annotated transcript pair | Defines the 137 eligible structural configurations before end-coverage filtering |
| Bulk developmental RNA | Two eligible specimens per age within a tissue | Changes in model share, local junctions, and common and extended terminal-exon coverage |
| Developing visual cortex | Barcode/UMI within an age–specimen library | Splice route, shared last-exon boundary and polyadenylation-site annotation on the same assigned molecule |
| ENCODE long-read BAMs | Primary read name within file and configuration | Splice route and aligned end, with file and experiment retained for inference |
| Reference models | GENCODE M21 transcript or individual RefSeq cDNA | Whether an observed route and end are jointly represented in that source |

## A structural screen independent of terminal coverage

The catalogue contained 224 distinct internal cassette contexts. At 131 contexts the old and new annotated models specified opposite routes through the same cassette, yielding 137 unique configurations after collapsing repeated tissue observations of the same event and unordered transcript pair. We required an identical strand-aware upstream boundary of the last exon and at least 500 nt between the two annotated ends. Seventeen configurations in 16 genes met these requirements (17/137, 12.4%). Two *Adgrl2* cassettes share the same transcript pair. Seven examples obtained separately from a time-staggered screen were tracked as secondary loci. All primary configurations, including those with no qualifying long reads, appear below.

## End coverage and internal junctions across developmental transitions

For 128 ENCODE RNA libraries we paired transcript estimates with the exact common and extended last-exon coverage windows and both cassette anchors. Another annotated gene overlapped a trimmed window in six configurations (*Fip1l1/Lnx1, G3bp2/Gm26582, Nprl3/Mpg, Arfip1/Gm37240, Pdxdc1/Ntan1* and *Kras/Etfrf1*). These loci were excluded from the bulk coverage test and retained for the splice-chain–resolved analyses. Ten of the remaining 11 configurations provided at least four eligible adjacent-stage contrasts. *Them7* did not reach this count ([Figure 1](bulk_changes.pdf)).

| Cassette | Contrasts | Tissues | ρ end ratio | ρ left | ρ right | ρ end, pair-only share |
|---|---|---|---|---|---|---|
| Lman2l | 47 | 12 | 0.386 | 0.288 | 0.225 | 0.377 |
| Adgrl2 (first cassette) | 38 | 10 | 0.647 | 0.608 | 0.595 | 0.455 |
| Adgrl2 (second cassette) | 46 | 11 | 0.689 | 0.288 | 0.247 | 0.553 |
| Zfp12 | 5 | 2 | 0.6 | 0.4 | 0.7 | 0.700 |
| Btrc | 38 | 12 | 0.608 | 0.364 | 0.215 | 0.516 |
| Ppp1r12a | 49 | 12 | 0.01 | 0.202 | 0.279 | 0.049 |
| Uggt1 | 36 | 12 | -0.216 | 0.103 | 0.034 | 0.447 |
| Gsta3 | 4 | 2 | 0.2 | 0.2 | 1 | −0.400 |
| Sema6a | 23 | 7 | 0.789 | 0.406 | -0.001 | 0.634 |
| Tpd52l2 | 51 | 12 | 0.159 | 0.058 | 0.14 | 0.321 |

Each correlation compares within-tissue changes in the share of the annotated longer model with changes in one feature. The primary share uses the sum of TPM across the gene. The sensitivity share uses the sum of the two nominated model TPMs. The locus-specific coefficients describe repeated tissue-stage comparisons, some sharing a stage or developmental trajectory. An apparent coefficient of 1 in four contrasts from two tissues has little generalizability.

At *Sema6a*, the end ratio tracked the model-share change across 23 high-coverage contrasts (ρ = 0.789). The two internal anchors gave 0.406 and −0.001. At *Btrc*, corresponding coefficients were 0.608, 0.364 and 0.215 across 38 contrasts. At *Ppp1r12a*, the end ratio gave 0.010 across 49 contrasts. *Uggt1* changed sign under the pair-only denominator (−0.216 to +0.447). Resampling entire tissues 2,500 times gave a percentile interval of 0.321 to 0.930 for the Sema6a end correlation. Its advantage over the left-anchor correlation ranged from 0.077 to 0.769 and over the right from 0.161 to 1.156. Leaving out each of the seven tissues in turn gave end correlations of 0.674 to 0.851. For Btrc the end-minus-left interval crossed zero (−0.038 to 0.478), whereas the end-minus-right interval ranged from 0.041 to 0.728. These descriptive intervals preserve shared stages within a tissue and are conditional on the eligible configurations.

## Molecular phasing in developing visual cortex

Eight age–specimen visual-cortex libraries sampled P14, P21, P28 and P56, with two libraries per age. Across 72,769,866 AllInfo records, we required both inclusion junctions or the exact bypass, the shared terminal-exon splice boundary, a mapped end within 50 nt of the specified terminus, and a concordant polyadenylation-site annotation. Cell barcode and UMI assignments that disagreed within a configuration were discarded. Six of 17 configurations had qualifying molecules. Both routes were represented at the proximal end in all six. At the proximal end of *G3bp2*, the inclusion estimates used 146 to 2,255 qualifying molecules per library. Distal-end measurements were unavailable under these filters ([Figure 2](cortical_molecules.pdf)).

| Gene | Proximal inclusion | Proximal skipping | Libraries with a route opposite to the two-model prediction |
|---|---|---|---|
| Lman2l | 19 | 12 | 2/8 |
| Fip1l1 | 545 | 17 | 8/8 |
| G3bp2 | 2744 | 1467 | 8/8 |
| Btrc | 93 | 16 | 5/8 |
| Pdxdc1 | 257 | 51 | 8/8 |
| Tpd52l2 | 3373 | 319 | 8/8 |

Widening the end tolerance to 100 nt retained the same six configurations and both proximal routes at each. Removing the polyadenylation-site requirement at 50 nt additionally admitted two inclusion and one skipping assignment at the first *Adgrl2* cassette and 27 skipping assignments at *Kras*. These sensitivities make the missingness mechanism important when comparing a catalogue of annotated ends with coverage in a single tissue.

## Independent long-read alignments resolve combinations in individual libraries

We examined 16,972,022 alignment records in 12 source BAMs. Eight files cover male and female gastrocnemius at P4 and P10 in B6CASTF1/J mice. Four cover two adult hippocampal experiments in B6NCrl mice. Each local BAM matched its ENCODE size and MD5. Fourteen of 17 primary configurations had an accepted read. At six loci both cassette routes occurred at both aligned ends in the pooled data. The final column shows how often all four occurred together within a file. Each count refers to a distinct primary read name within a configuration and file. Data from one read can inform two *Adgrl2* cassettes ([Figure 3](g3bp2_phase.pdf)).

| Gene | Proximal incl. | Proximal skip | Distal incl. | Distal skip | Files with all four / 12 |
|---|---|---|---|---|---|
| Lman2l | 705 | 279 | 6 | 7 | 1 |
| Fip1l1 | 477 | 60 | 208 | 17 | 8 |
| G3bp2 | 3119 | 747 | 838 | 398 | 12 |
| Adgrl2 | 4 | 7 | 0 | 3 | 0 |
| Adgrl2 | 5 | 4 | 0 | 3 | 0 |
| Zfp12 | 138 | 56 | 0 | 0 | 0 |
| Nprl3 | 18 | 16 | 0 | 1 | 0 |
| Btrc | 464 | 58 | 24 | 6 | 3 |
| Ppp1r12a | 0 | 0 | 0 | 0 | 0 |
| Arfip1 | 0 | 0 | 86 | 388 | 0 |
| Uggt1 | 118 | 23 | 1 | 0 | 0 |
| Pdxdc1 | 723 | 98 | 7 | 3 | 1 |
| Gsta3 | 0 | 0 | 0 | 0 | 0 |
| Them7 | 0 | 0 | 0 | 0 | 0 |
| Sema6a | 21 | 40 | 0 | 0 | 0 |
| Tpd52l2 | 147 | 100 | 7 | 8 | 2 |
| Kras | 0 | 0 | 3 | 348 | 0 |

At *G3bp2*, 98 of 367 proximal and 98 of 361 distal classified muscle reads included the cassette. In hippocampus 3,021 of 3,499 proximal and 740 of 875 distal reads included it. Pooling tissues suggests that the distal group has lower inclusion odds (odds ratio 0.504). A Mantel–Haenszel calculation stratified by file gave 0.905 (conditional read-level 95% interval 0.756–1.084). Estimates were 0.987 in muscle and 0.873 in hippocampus. Tissue and library composition account for much of the pooled difference. The interval quantifies read sampling conditional on these files. Biological generalization would require independent animals and tissue-matched developmental replication.

A stringent check for a visible soft-clipped poly(A) or complementary poly(T) tract found only two distal-inclusion and one proximal-inclusion reads at *G3bp2*. Thus the BAM evidence establishes the position of an aligned end. Biochemical cleavage at every such position remains unverified. Cortical site annotations provide complementary evidence for proximal molecules. Long-read capture, RNA integrity and file-specific processing can alter both end recovery and observed frequencies.

The 5,102 accepted *G3bp2* reads were distributed unevenly across the two tissues. Hippocampal files contributed 3,499 of 3,866 proximal reads (90.5%) and 875 of 1,236 distal reads (70.8%). Within hippocampus the inclusion fractions were 86.3% proximal and 84.6% distal. Within muscle they were 26.7% and 27.1%. Pooling the tissues gives disproportionate weight to the high-inclusion tissue at the proximal end. This accounts for much of the apparent distal depletion after the files are combined. Omitting both files belonging to each ENCODE experiment in turn yielded file-stratified odds ratios from 0.876 to 0.997. The same omissions gave unstratified values from 0.203 to 0.561. These estimates concern the sampled alignments. The six experiments span different ages and strains, which precludes a tissue-only interpretation of the difference in inclusion.

## Sensitivity to the number of supporting reads

The initial phasing endpoint requires one accepted read in each of four cells. A stronger condition asks for repeated recovery of every cell within the same file. All six four-cell configurations still had at least three reads per cell when files were pooled. At that threshold only *G3bp2* (11 files) and *Fip1l1* (two files) had all four cells in an individual file. At five reads per cell, *G3bp2* qualified in ten files and no other configuration qualified in a single file. At ten reads per cell it qualified in eight files, and at twenty reads per cell in two. At any count threshold, the 12 files and six ENCODE experiments remain the higher-level sampling units. This analysis distinguishes recovery of a structure from evidence that it is repeatedly sampled at a given depth ([Figure 4](support_threshold.pdf)).

A failed count threshold can reflect limited sampling at one RNA end or of one splice route. To distinguish these cases, we held the two end totals and the two splice-route totals fixed in every file. For a threshold of five in each of four cells, each of these four margins must contain at least ten reads. This condition is also sufficient for some integer table with these margins to meet the threshold. Only 16 of the 204 configuration–file pairs could meet it. Twelve were *G3bp2*, three were *Fip1l1* and one was *Btrc*. Ten of the twelve *G3bp2* files and none of the other four feasible files met it. The remaining 188 pairs cannot distinguish a lack of four-way support from insufficient sampling of an end or a route at this threshold.

Across the 14 configurations with accepted reads, 44 different combinations of internal route and aligned end were observed. Nineteen of the 44, supported by 3,795 read assignments, lacked a matching route and end among the full set of same-gene M21 models using a 50-nt annotation tolerance. Extending the annotation tolerance to 100 nt left these counts unchanged. Requiring exact equality to the annotated end raised the count to 21 combinations. The assignments count evidence within a configuration, so the two *Adgrl2* cassettes can reuse a read. This census quantifies dependence on a particular annotation release and end tolerance.

## Annotation dependence at G3bp2

Enumerating every GENCODE M21 model at the same gene tests a stricter explanation than inspecting only the two nominated models. Across the 14 configurations with informative ENCODE alignments, each had at least one route and end combination absent from the complete same-gene M21 catalogue at a 50-nt tolerance. Two configurations concern the same Adgrl2 gene. This result is conditional on the terminal splice boundary and end tolerance. It cannot determine whether a molecule reaching an annotated end had been cleaved at that nucleotide ([Figure 5](annotated_reads.pdf)).

At G3bp2, two M21 skipping models had a distal end, and one including model had a proximal end. In the independent alignments, distal inclusion and proximal skipping were supported by 838 and 747 reads. We examined curated and predicted mouse RefSeq transcripts to determine how much of this apparent annotation gap survived a change of reference. Five curated including RNAs and three curated skipping RNAs matched the shared terminal boundary and mapped to the distal cluster on GRCm38. A further predicted skipping RNA mapped to the same cluster. The distal including form consequently has independent reference support. All nine RefSeq records ended distally under this test. The additional finding at the proximal position is direct support for both internal routes, with the limitations on aligned termini described above. [Curated inclusion transcript](https://www.ncbi.nlm.nih.gov/nuccore/NM_011816.4) · [Curated skipping transcript](https://www.ncbi.nlm.nih.gov/nuccore/NM_001080795.2)

## Separating tissue composition from splice choice

The same cassette can show a pooled end difference even when proximal and distal RNAs within a tissue have similar inclusion. Hippocampal libraries supplied 3,499 of 3,866 proximal reads (90.5%) and 875 of 1,236 distal reads (70.8%). Inclusion was common in the hippocampal libraries and much rarer in gastrocnemius. Pooling therefore gave the distal sample a larger contribution from the tissue with lower inclusion. Pooling also weights libraries according to their coverage of each end ([Figure 6](measurement_figure.pdf)).

We partitioned the distal-minus-proximal inclusion difference on the percentage-point scale. For a component with inclusion fraction q and share of the reads w, the change in wq equals mean(w) × change(q) plus mean(q) × change(w), using arithmetic means of the two ends. We applied the identity first across tissues and then across files within each tissue. The observed −12.88 points comprised −11.54 points from the change in tissue composition, −0.04 points from the change in file composition within tissues and −1.30 points from changes in inclusion within files. Collapsing the two composition levels into a single file-level partition gave −11.54 points of composition and −1.34 points of within-file change. These are exact descriptions of the deposited reads. They depend on the tissue mixture and provide no estimate of RNA abundance in an animal.

Omitting each of the six experiments, including both files from that experiment, gave between-tissue contributions from −38.64 to −9.36 points. The within-file contribution ranged from −1.67 to +0.16 points. The large change after omitting ENCSR926OGQ reflects its contribution of 840 distal hippocampal reads. Both end choice and internal splice choice can vary biologically across organs. This comparison identifies the part of the pooled difference that a changing sample mixture already explains.

## Cleavage-site evidence across the last exon

Restricting the first screen to two annotated ends can conceal other combinations. We independently read all 16,972,022 ENCODE alignments again, retaining the continuous 3′ coordinate for every qualifying *G3bp2* read with the same terminal splice boundary and either exact internal route. This recovered 5,763 distinct file–read observations. The two original 50-nt windows recovered exactly the original four counts. We compared the entire endpoint distribution with the GRCm38 bulk and single-cell PolyASite atlases. Cluster membership uses the final aligned genomic base and the strand-specific, zero-based half-open atlas interval. The public atlases measure 3′ ends across other specimens; the ENCODE reads supply the link to the internal junctions. [Bulk 3′-end atlas](https://doi.org/10.1093/nar/gkz918) · [Single-cell 3′-end atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701536/) ([Figure 7](end_regions.pdf))

Three bulk-atlas clusters illustrate the extra information. The distal cluster at chr5:92,052,161 (one-based representative, minus strand) contained 835 inclusion and 397 bypass reads, with both routes in all 12 files. A middle cluster at 92,053,716 contained 183 inclusion and 152 bypass reads, with both in 11 files. Nine bulk 3′-end protocols supported each cluster. The proximal cluster at 92,054,499 contained 2,786 inclusion and 697 bypass reads, with both in all 12 files and support from five bulk protocols. The narrower single-cell atlas intervals captured 832/396, 144/126 and 938/353 inclusion/bypass reads, respectively. All three representatives had a single-cell atlas stringency value of 94. That score describes atlas filtering. It cannot certify individual long reads as cleavage products.

The distal modal alignment ended three bases from the M21 coordinate and coincided with the bulk-atlas representative after coordinate conversion. A canonical AATAAA hexamer began 23 nt upstream of that mode. Of 1,236 distal-window reads, 1,219 remained within 10 nt of the M21 end. At the proximal end, only two of 3,866 remained within 10 nt; the mode was displaced 29 nt and its downstream 20 bases contained 13 adenines. Alternative motifs occurred around the atlas representative. Internal priming, end processing and alignment through locally A-rich sequence remain plausible contributors to this distribution. Only one proximal and two distal reads met the stringent soft-clipped-tail criterion. Together the atlases support several processing regions, while the assignments of individual molecules to a particular cleavage nucleotide remain uncertain.

Across the broader catalogue, 27 of 34 configured end entries fell within 50 nt of a same-strand bulk-atlas interval and 32 of 34 of a single-cell atlas interval. Both ends were supported within that distance for 10 of 17 and 15 of 17 configurations, respectively. The denominator counts each configured end, including shared ends. The single-cell count uses the released catalogue at all stringency levels. Nearby cluster membership cannot determine which internal route feeds the site in any tissue.

## Discussion

At least three phenomena can generate an apparent switch between models with nested ends. A terminal change can redistribute coverage across their shared and extended regions. A cassette change can redistribute the informative splice reads. Cell populations with different cassette and end usage can change in abundance. Here, *Sema6a* illustrates unequal agreement across features, *Uggt1* illustrates denominator sensitivity, and *G3bp2* directly demonstrates the consequences of pooling libraries. At *G3bp2* the interval-overlap filter removes bulk terminal coverage, yet splice-chain–resolved alignments retain all four outcomes within every individual file. These are complementary tests of different claims.

Single-nucleus long reads from human brain have shown that apparent coupling between exon and poly(A) site usage in pooled data can weaken within defined cell types. Here the measured mixture is between hippocampal and muscle libraries. The within-file analysis resolves which combinations occur on single mouse RNAs, while the cell of origin remains unknown. [Hardwick et al.](https://doi.org/10.1038/s41587-022-01231-3)

The six configurations with both routes at both aligned ends constitute a lower bound among the 17 selected configurations in the surveyed alignments. They do not measure biological independence or its prevalence across transcriptomes. A nonzero count can refute an exclusive two-model coupling under the alignment definition. Distal truncation, incomplete annotations and state-dependent sampling remain plausible explanations for apparent absence. Long-read protocol benchmarks have documented differences in transcript reconstruction and quantification across approaches, making agreement between distinct observation types particularly relevant here. [LRGASP benchmark](https://doi.org/10.1038/s41592-024-02298-3) A causal attribution of developmental DTU to cleavage or splicing would require a perturbation with direct measurements of both features. The three secondary examples with strong end correlations were ascertained by their timing and cannot supply an unbiased numerator.

## Methods and reproducibility

**Data and code availability.** Figure source data, analysis scripts and supplementary material are available at  
[https://github.com/Kohze/developmental-terminal-exon-dtu](https://github.com/Kohze/developmental-terminal-exon-dtu).

Coordinates are GENCODE mouse M21 on GRCm38. Exons were converted from one-based closed to zero-based half-open intervals. Distances were calculated in transcript orientation. Common and extended windows were trimmed at each edge by the smaller of 75 nt and 10% of window length. Exact coverage was averaged across bases, filling absent signal with zero. Ratios were formed only for positive common coverage. Opposite-strand signal tracks were excluded. Junctions used inclusion divided by inclusion plus direct bypass on each anchor, oriented to the route predicted in the distal transcript model. Per-library primary filters required gene TPM ≥1 and ≥20 informative reads on each anchor. An age mean required two eligible specimens, and comparisons used adjacent age codes within the same tissue. We report Spearman coefficients and retain sensitivity results in the code.

BAM analysis accepted primary mapped records with mapping quality ≥30, excluding secondary and supplementary alignments, duplicates and failed quality checks. Both inclusion gaps or the direct bypass required at least eight adjacent aligned bases on each side. The terminal splice boundary had to agree exactly, and the strand-oriented aligned end had to fall within 50 nt of the annotated end. Sequence orientation was taken from the event; this pipeline does not require independent transcript-strand tags. A terminal soft clip of at least ten bases, at least eight of the adjacent ten consistent with poly(A/T), was a separate sensitivity check. File-specific counts were assessed before pooling. [ENCODE gastrocnemius](https://www.encodeproject.org/experiments/ENCSR734WEK/) · [ENCODE hippocampus](https://www.encodeproject.org/experiments/ENCSR926OGQ/) · [AllInfo archive](https://data.nemoarchive.org/biccn/grant/rf1_tilgner/tilgner/transcriptome/scell/oxford_nanopore/mouse/processed/other/)

## Supplementary event and sample identifiers

The following tables use GENCODE M21 and GRCm38. The four boundaries are the lower-coordinate external anchor, cassette start, cassette end and upper-coordinate external anchor. The two *Adgrl2* entries use different internal cassettes and the same terminal models.

| Cassette | Gene identifier | Outer left | Cassette start | Cassette end | Outer right |
| --- | --- | --- | --- | --- | --- |
| Lman2l | ENSMUSG00000001143.13 | 36428461 | 36429422 | 36429455 | 36438749 |
| Fip1l1 | ENSMUSG00000029227.15 | 74572585 | 74585045 | 74585072 | 74587002 |
| G3bp2 | ENSMUSG00000029405.16 | 92058070 | 92063336 | 92063435 | 92064324 |
| Adgrl2 A | ENSMUSG00000028184.12 | 148817928 | 148821279 | 148821408 | 148822954 |
| Adgrl2 B | ENSMUSG00000028184.12 | 148847032 | 148849765 | 148849804 | 148850835 |
| Zfp12 | ENSMUSG00000029587.16 | 143240080 | 143240319 | 143240415 | 143244061 |
| Nprl3 | ENSMUSG00000020289.15 | 32253949 | 32255438 | 32255568 | 32263024 |
| Btrc | ENSMUSG00000025217.15 | 45363886 | 45423132 | 45423240 | 45456532 |
| Ppp1r12a | ENSMUSG00000019907.10 | 108252924 | 108253324 | 108253495 | 108259755 |
| Arfip1 | ENSMUSG00000074513.9 | 84527798 | 84529169 | 84529265 | 84534586 |
| Uggt1 | ENSMUSG00000037470.14 | 36176327 | 36176775 | 36176799 | 36177517 |
| Pdxdc1 | ENSMUSG00000022680.14 | 13834846 | 13836385 | 13836615 | 13837042 |
| Gsta3 | ENSMUSG00000025934.15 | 21240659 | 21244937 | 21245032 | 21249750 |
| Them7 | ENSMUSG00000055312.2 | 105224380 | 105284600 | 105284685 | 105297725 |
| Sema6a | ENSMUSG00000019647.16 | 47270773 | 47276418 | 47276469 | 47276585 |
| Tpd52l2 | ENSMUSG00000000827.18 | 181508267 | 181510503 | 181510530 | 181511573 |
| Kras | ENSMUSG00000030265.14 | 145220724 | 145225073 | 145225197 | 145232094 |

Transcript model accessions and strand-oriented terminal positions are given below.

| Cassette | Model A | Model B | Proximal | Distal | Distal route |
| --- | --- | --- | --- | --- | --- |
| Lman2l | ENSMUST00000115011.7 | ENSMUST00000125304.7 | 36423185 | 36422064 | skip |
| Fip1l1 | ENSMUST00000113535.8 | ENSMUST00000113536.7 | 74596145 | 74598800 | include |
| G3bp2 | ENSMUST00000113127.6 | ENSMUST00000202258.3 | 92054499 | 92052163 | skip |
| Adgrl2 A | ENSMUST00000106128.6 | ENSMUST00000200543.4 | 148816092 | 148815585 | include |
| Adgrl2 B | ENSMUST00000106128.6 | ENSMUST00000200543.4 | 148816092 | 148815585 | include |
| Zfp12 | ENSMUST00000032591.14 | ENSMUST00000077485.10 | 143247948 | 143248834 | include |
| Nprl3 | ENSMUST00000020530.11 | ENSMUST00000141859.7 | 32231962 | 32231262 | skip |
| Btrc | ENSMUST00000065601.12 | ENSMUST00000111936.3 | 45529289 | 45530013 | include |
| Ppp1r12a | ENSMUST00000219263.1 | ENSMUST00000219759.1 | 108277351 | 108279984 | skip |
| Arfip1 | ENSMUST00000098990.9 | ENSMUST00000143514.2 | 84497735 | 84496092 | skip |
| Uggt1 | ENSMUST00000046875.13 | ENSMUST00000174266.7 | 36143485 | 36140026 | include |
| Pdxdc1 | ENSMUST00000023361.11 | ENSMUST00000115804.8 | 13834159 | 13833147 | include |
| Gsta3 | ENSMUST00000027067.14 | ENSMUST00000121676.7 | 21265021 | 21265661 | skip |
| Them7 | ENSMUST00000068813.2 | ENSMUST00000131060.1 | 105379035 | 105379796 | include |
| Sema6a | ENSMUST00000019791.13 | ENSMUST00000135790.7 | 47247439 | 47245253 | skip |
| Tpd52l2 | ENSMUST00000069712.8 | ENSMUST00000108799.9 | 181515387 | 181516256 | skip |
| Kras | ENSMUST00000032399.11 | ENSMUST00000111710.7 | 145220244 | 145216698 | skip |

| ENCODE file | Experiment | Records scanned | MD5 |
|---|---|---|---|
| ENCFF643TDK | ENCSR964OKW | 1087322 | a40e8d99591050a4204188dc61d81e37 |
| ENCFF495MGN | ENCSR734WEK | 1189187 | 5e98c500da889d79a2ea38fd57527477 |
| ENCFF107OBP | ENCSR524XLA | 1227912 | b237a6b8d1072417beedf5fe2bb19758 |
| ENCFF757HQI | ENCSR524XLA | 825324 | 6228fa0b160a671864b69215d85fe98a |
| ENCFF790IBF | ENCSR754VEZ | 1223718 | 6575eb047183851dd03ca2bda314752a |
| ENCFF821NRP | ENCSR964OKW | 1119087 | e1d90e05e19aa850a42fc8bfe4e5f6f0 |
| ENCFF428AJY | ENCSR214HSG | 1400825 | 939dea6ab86cbaf95c18aa57e4b2874e |
| ENCFF648REP | ENCSR214HSG | 1375840 | 789fead9c706fe62773c158a0437c587 |
| ENCFF131HHK | ENCSR926OGQ | 2880647 | 4c3bd355bd7c6867b99796afe622afc6 |
| ENCFF764ZXE | ENCSR926OGQ | 3031750 | d07b36fcc0743b94c0d32577674074dc |
| ENCFF691USV | ENCSR754VEZ | 643461 | e0d5ae290f863cbe6ab7d67311a4db09 |
| ENCFF690TKD | ENCSR734WEK | 966949 | f2cf2a41dee8975a447c693d9b38dc58 |

The accompanying scripts run from the project root and use the existing GENCODE annotation, developmental specimen and transcript manifests, and the 12 verified ENCODE BAM files. The file-stratified analysis embeds the per-file four-cell counts to make its calculations independent of a repeat download.

Supplementary Figures S1–S17 show the bulk contrasts and individual long-read libraries for each primary configuration. Zero cells and configurations with no eligible bulk contrasts are retained.

## References

1. Reese F, Williams B, Balderrama-Gutierrez G, Wyman D et al. The ENCODE4 long-read RNA-seq collection reveals distinct classes of transcript structure diversity. *bioRxiv : the preprint server for biology* (2023). [Publication](https://doi.org/10.1101/2023.05.15.540865)

2. Kennedy D, French J, Guitard E, Ru K et al. Characterization of G3BPs: tissue specific expression, chromosomal localisation and rasGAP(120) binding studies. *Journal of cellular biochemistry* (2001). [Publication](https://doi.org/10.1002/jcb.1277)

3. Joglekar A, Hu W, Zhang B, Narykov O et al. Single-cell long-read sequencing-based mapping reveals specialized splicing patterns in developing and adult mouse and human brain. *Nature neuroscience* (2024). [Publication](https://doi.org/10.1038/s41593-024-01616-4)

4. Harb K, Richter M, Neelagandan N, Magrinelli E et al. Pum2 and TDP-43 refine area-specific cytoarchitecture post-mitotically and modulate translation of Sox5, Bcl11b, and Rorb mRNAs in developing mouse neocortex. *eLife* (2022). [Publication](https://doi.org/10.7554/elife.55199)

5. Pardo-Palacios FJ, Wang D, Reese F, Diekhans M et al. Systematic assessment of long-read RNA-seq methods for transcript identification and quantification. *Nature methods* (2024). [Publication](https://doi.org/10.1038/s41592-024-02298-3)

6. Frankish A, Diekhans M, Jungreis I, Lagarde J et al. GENCODE 2021. *Nucleic acids research* (2021). [Publication](https://doi.org/10.1093/nar/gkaa1087)

7. Herrmann CJ, Schmidt R, Kanitz A, Artimo P, Gruber AJ, Zavolan M. PolyASite 2.0: a consolidated atlas of polyadenylation sites from 3′ end sequencing. *Nucleic Acids Research* (2020). [Publication](https://doi.org/10.1093/nar/gkz918)

8. Moon Y, Herrmann CJ, Mironov A, Zavolan M. PolyASite v3.0: a multi-species atlas of polyadenylation sites inferred from single-cell RNA-sequencing data. *Nucleic Acids Research* (2025). [Publication](https://doi.org/10.1093/nar/gkae1043)

9. Hardwick SA, Hu W, Joglekar A, Fan L et al. Single-nuclei isoform RNA sequencing unlocks barcoded exon connectivity in frozen brain tissue. *Nature Biotechnology* **40**, 1082–1092 (2022). [Publication](https://doi.org/10.1038/s41587-022-01231-3)
