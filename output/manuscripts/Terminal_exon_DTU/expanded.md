# Distinguishing internal splice choice from RNA end usage in developmental transcript switching

<span class="authors"><span class="name">Robin Gounder</span><sup>1</sup>, <span class="name">Samuel Schmidt</span><sup>1,2</sup></span>  
<sup>1</sup>Vaionex Corporation · <sup>2</sup>Cornell University  
Correspondence: [robin@vaionex.com](mailto:robin@vaionex.com)  
10 December 2026

## Abstract

When transcript models differ at both an internal exon and their RNA ends, a change in relative abundance leaves the underlying splice choice ambiguous. Among 137 exact event and transcript-pair configurations from a developmental screen, 17 combined an internal splice difference with nested last-exon ends at least 500 nt apart. Six had both splice routes at both aligned ends in pooled ENCODE reads. At *G3bp2*, the inclusion odds ratio for the 99-nt cassette at the distal versus proximal end changed from 0.50 across pooled reads to 0.91 after stratification by file. An independent whole-brain survey recovered all four combinations within 21 of 48 mice using the original end windows and seven using narrower cleavage-cluster intervals. Bypass of a second, 119-nt exon changes the predicted coding sequence. Hippocampal cDNA reads exactly matched the complete coding sequences for 382- and 349-amino-acid forms. In human frontal cortex, 17 of 115 long-read libraries supported a bypass model, and 77 of 188 eligible GTEx BA9 donors had at least two direct bypass reads in an independent short-read analysis. A search of public mass spectra recovered the retained-sequence comparator but yielded no accepted match for the human bypass peptide. The data establish recurrent splice configurations, with end assignments sensitive to the cleavage interval and translation of the shortened products unresolved.

**Keywords** <span class="keywords">differential transcript usage, alternative splicing, alternative polyadenylation, long-read RNA sequencing, mouse development, G3bp2</span>.

## Introduction

An annotated transcript is a joint model of its start, internal junction chain and end. Models that differ in two features can exchange rank even when the features vary independently in cells. A short read spanning a cassette boundary supplies direct information about local splicing. A short read in the extended region of a terminal exon supplies information about transcription beyond a proximal end. Neither read phases the features on the same RNA. Long reads can phase them, provided that each molecule spans the cassette, the shared last-exon boundary and the end under study.

Tissue surveys found widespread variation in isoform usage in humans and other mammals.<sup><a href="#ref-1">1</a>,<a href="#ref-2">2</a></sup> Across developing organs, the timing of splice changes also varies by lineage.<sup><a href="#ref-3">3</a></sup> RNA ends supply a second source of developmental variation. Distal polyadenylation becomes more frequent over mouse embryogenesis, brain RNAs can carry unusually long 3′ untranslated regions, and alternative transcription accounts for much of the isoform diversity in developing cerebellum.<sup><a href="#ref-4">4</a>,<a href="#ref-5">5</a>,<a href="#ref-6">6</a></sup> These observations motivate testing which feature changes when the abundance of a transcript model changes.

The ENCODE4 long-read study represented each transcript by its start, internal junction chain and end.<sup><a href="#ref-7">7</a></sup> Kennedy and colleagues had already cloned the two mouse and human G3BP2 splice isoforms and described tissue-specific protein expression. The 99-nt mouse cassette examined here corresponds in length to their 33-amino-acid difference.<sup><a href="#ref-8">8</a></sup> Kennedy and colleagues also cloned a third mouse transcript, provisionally named G3BP-2c. They predicted a truncated product and reported that they could not detect the corresponding protein.<sup><a href="#ref-8">8</a></sup> Its correspondence to either coding sequence tested here remains unresolved. *Bcl11b* also has independent developmental evidence for alternative 3′-end usage.<sup><a href="#ref-9">9</a></sup> Single-cell long reads resolve splice and terminal variation across developing brain cell types.<sup><a href="#ref-10">10</a></sup> We ask a narrower question within a defined mouse developmental catalogue. How frequently do selected transcript pairs conflate an internal cassette with nested ends, and how well do the corresponding signals agree in bulk and on individual RNAs? The evaluated denominator comprises junction-supported, annotation-resolved exchanges. It cannot provide a prevalence estimate for all expressed mouse genes.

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

The 99-nt *G3bp2* cassette increased in inclusion across both mouse and human brain development in the comparative atlas.<sup><a href="#ref-3">3</a></sup> In mouse neural tube, we measured the two inclusion junctions separately in two ENCODE biosamples per age. Relative to the direct bypass, mean inclusion rose by 33.7 and 35.4 percentage points from E11.5 to E15.5. Both E15.5 specimens exceeded both E11.5 specimens at each junction, with at least 353 informative reads per denominator. These measurements concern the 99-nt exon. Assigning its splice choice to a particular RNA end requires a molecule that spans both features.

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

## Splice routes across the screened terminal region

Restricting the first screen to two annotated ends can conceal other combinations. We independently read all 16,972,022 ENCODE alignments again, retaining the continuous 3′ coordinate for every qualifying *G3bp2* read with the same terminal splice boundary and either exact internal route. This recovered 5,763 distinct file–read observations. The two original 50-nt windows recovered exactly the original four counts. We compared the entire endpoint distribution with the GRCm38 bulk and single-cell PolyASite atlases. Cluster membership uses the final aligned genomic base and the strand-specific, zero-based half-open atlas interval. The public atlases measure 3′ ends across other specimens; the ENCODE reads supply the link to the internal junctions.<sup><a href="#ref-11">11</a>,<a href="#ref-12">12</a></sup> ([Figure 7](end_regions.pdf))

The screen included every minus-strand atlas interval overlapping chr5:92,051,500–92,055,053 (GRCm38, zero-based, half-open). This window extends beyond the distal M21 end. Of 11 bulk v2 intervals, seven contained at least one inclusion and one bypass read after pooling the 12 files. Five contained both routes in at least one file. Three contained both in at least 11 of the 12 files. The distal cluster at chr5:92,052,161 (one-based representative, minus strand) contained 835 inclusion and 397 bypass reads, with both routes in all 12 files. A middle cluster at 92,053,716 contained 183 inclusion and 152 bypass reads, with both in 11 files. Nine bulk 3′-end protocols supported each cluster. The proximal cluster at 92,054,499 contained 2,786 inclusion and 697 bypass reads, with both in all 12 files and support from five bulk protocols. The narrower single-cell atlas intervals captured 832/396, 144/126 and 938/353 inclusion/bypass reads, respectively. All three representatives had a single-cell atlas stringency value of 94. That score describes atlas filtering. It cannot certify individual long reads as cleavage products.

The middle interval allowed us to test whether pooled inclusion also differed between two independently mapped end regions. Inclusion accounted for 183 of 335 middle reads and 2,786 of 3,483 proximal reads. The middle-versus-proximal inclusion odds ratio was 0.301 pooled and 1.055 after Mantel–Haenszel stratification by file (conditional read-level 95% interval 0.781–1.426). Hippocampus supplied 44.5% of the middle reads and 89.6% of the proximal reads. At both intervals the hippocampal reads had higher inclusion than the muscle reads. Under the v3 interval definitions, the pooled and within-file ratios were 0.430 and 1.091 (0.777–1.531), respectively. Across all 31 v3 intervals, 13 contained both routes after pooling, 11 contained both in at least one file, and two contained both in at least 11 files. The middle v3 interval contained both in ten files.

The distal modal alignment ended three bases from the M21 coordinate and coincided with the bulk-atlas representative after coordinate conversion. A canonical AATAAA hexamer began 23 nt upstream of that mode. Of 1,236 distal-window reads, 1,219 remained within 10 nt of the M21 end. At the proximal end, only two of 3,866 remained within 10 nt; the mode was displaced 29 nt and its downstream 20 bases contained 13 adenines. Alternative motifs occurred around the atlas representative. Internal priming, end processing and alignment through locally A-rich sequence remain plausible contributors to this distribution. Only one proximal and two distal reads met the stringent soft-clipped-tail criterion. Together the atlases support several processing regions, while the assignments of individual molecules to a particular cleavage nucleotide remain uncertain.

Across the broader catalogue, 27 of 34 configured end entries fell within 50 nt of a same-strand bulk-atlas interval and 32 of 34 of a single-cell atlas interval. Both ends were supported within that distance for 10 of 17 and 15 of 17 configurations, respectively. The denominator counts each configured end, including shared ends. The single-cell count uses the released catalogue at all stringency levels. Nearby cluster membership cannot determine which internal route feeds the site in any tissue.

## Cell-class recovery and cortical splice choice

At a fixed proximal end of *G3bp2*, the inclusion fraction was 24.8 to 55.0 percentage points higher in the neuronal group than in glia in each of eight visual-cortex libraries. The 4,211 qualifying unique molecular identifiers (UMIs) belonged to 3,086 cell barcodes. Giving each qualifying barcode equal weight retained a 25.5 to 53.2-point difference. Of the 615 barcodes with at least two eligible UMIs, 126 contained both routes. The neuronal label includes progenitors. Cell identity and splice route describe a recovered, barcoded sample.

The pooled proximal inclusion fraction increased by 18.9 to 38.3 points across the four P14-to-P56 specimen comparisons. A two-component calculation assigned 70 to 90% of these increases to the changing class shares of qualifying molecules. Those shares depend on both the number of captured cells and the number of qualifying tags recovered per cell. We counted all 77,718 library-specific labelled barcodes in 72,769,866 AllInfo records, including barcodes with zero qualifying *G3bp2* tags. We expressed the pooled inclusion fraction as a class-weighted mean, with weight proportional to the class’s share of all barcodes multiplied by its qualifying tags per barcode. We replaced the two weights and the class inclusion fractions in all six orders and averaged each component’s contribution.

Changing the mix of all labelled barcodes contributed −4.2 to +11.7 points. Changing class-specific tag recovery contributed +14.7 to +21.2 points, the largest component in all four comparisons. Within-class inclusion contributed +1.8 to +12.0 points. Tag recovery combines expression, end and junction coverage, amplification and sampling. Splitting tag recovery into all-gene reads per barcode and qualifying tags per all-gene read gave contributions of +11.5 to +14.6 and +2.0 to +7.9 points, respectively, averaged over all 24 replacement orders. Thus differences in relative sequencing depth across cell classes accounted for much of the recovery component. The four contrasts reuse two specimens per age. Cell proportions in intact cortex remain unknown. ([Figure 8](cortical_capture.pdf))

## Two cassette choices and the complete coding sequence of G3bp2

The 99-nt cassette can occur on two coding backgrounds. In the visual-cortex atlas we counted 10,398 nonconflicting library–barcode–UMI tags resolving both that cassette and a 119-nt exon closer to the transcript end. Among tags retaining the 119-nt exon, 6,511 retained and 3,702 skipped the 99-nt cassette. Among tags skipping the 119-nt exon, the corresponding counts were 160 and 25. Requiring the proximal annotated end retained 61 and 19 tags in the latter group. The odds ratio for 99-nt retention with versus without the 119-nt exon, stratified by library and subtype, changed from 0.54 (95% interval 0.35–0.84) to 1.36 (0.78–2.37) after fixing that end. The dependence estimate is sensitive to which molecules qualify.

We reconstructed the coding sequences for all four combinations using the annotated start. The 99-nt exon contributes 33 amino acids in frame. Skipping the 119-nt exon shifts the frame and moves the predicted stop 181 nt upstream within the final exon. This shortens each predicted protein by 100 amino acids, from 482 to 382 or from 449 to 349. The exact bypass (GRCm38 chr5:92,055,054–92,056,268, minus strand) occurs in none of the ten M21 locus models and seven of 49 overlapping GENCODE M39 models, with five coding for 382 and two for 349 amino acids. The newer annotation already represents both short forms.

We tested the coding prediction against individual ENCODE hippocampal cDNA reads by requiring an uninterrupted, exact nucleotide match from the annotated start through the predicted stop. Of 59 junction-resolved reads with the 382-amino-acid configuration, 49 matched the complete coding sequence. Seven of eight reads matched the complete 349-amino-acid sequence. Both short forms were recovered in both hippocampal experiments. Ten exact 382-form reads ended inside the proximal PolyASite v3 interval and six inside the distal interval. Four exact 349-form reads ended in the distal interval. Thus at least one shorter coding form spans two annotated terminal regions. These are RNA observations. Protein abundance and function require a protein-level measurement.

The answer to whether all four coding sequences occur at both ends depends on the end boundary ([Figure 9](two_exon_coding.pdf)). Within 50 nt of the proximal or distal atlas representative, experiment ENCSR926OGQ contained all eight coding-sequence and end combinations. Its two complete 349-form reads near the proximal representative fell outside the narrower atlas interval. Across the two experiments, three 349-form reads ended within the proximal 50-nt window and zero inside the proximal atlas interval. The complete coding sequence is well supported. Assignment to a specific cleavage cluster carries a separate uncertainty.

Of the seven exact 349-form hippocampal reads, one came from ENCSR214HSG and six from ENCSR926OGQ. The corresponding 382-form counts were 12 and 37. Thus both experiments support each coding sequence, but the end assignment for the 349 form rests predominantly on one experiment.

## A third splice choice and the predicted RNA-binding region

In an independent E14.5 cortical PacBio dataset, we tested the original 17 configurations against whole-genome alignments.<sup><a href="#ref-13">13</a>,<a href="#ref-14">14</a></sup> Only *G3bp2* had both routes at both annotated ends. Proximal reads numbered 23 inclusion and 46 bypass, and distal reads numbered three and five. One neuronal record carried both cassette bypasses and the complete predicted start-to-stop sequence with an additional six-base deletion. It aligned uniquely at the locus (MAPQ 60), with a third splice acceptor six bases inside the reference exon. Its entire 347-amino-acid coding sequence matched the three-choice prediction.

We tested that acceptor in the 12 ENCODE files. Sixteen records resolved all three choices and used the alternative acceptor. Twelve exactly matched a complete coding sequence, ten for the 480-amino-acid form and two for the 447 form, across four experiments in total. None combined the alternative acceptor with the 119-nt bypass. Across eight postnatal visual-cortex libraries, all 6,021 tags that specified all three choices used the reference acceptor. Thus the six-base splice shift recurs on other molecules, whereas the complete 347-form sequence rests on one embryonic record. Four of 54 current Ensembl mouse models include the alternative acceptor, compared with zero of ten M21 models. These four annotate the 480- or 447-amino-acid coding length.

The 119-nt bypass changes the predicted RNA-binding region. Against the 482-amino-acid mouse UniProt sequence, the bypass retains residues 1–352 followed by a 30-residue alternative tail.<sup><a href="#ref-15">15</a></sup> It preserves the first 22 of 79 reference residues in the annotated RNA-recognition motif (331–409) and replaces the downstream RG-rich region. The same tail follows residue 319 when the 99-nt cassette is also skipped. Human Ensembl models predict the corresponding 381- and 348-amino-acid forms, both ending in a related 29-residue tail.

We compared those models with an independently deposited frontal-cortex catalogue and its Bambu full-length and unique count matrices.<sup><a href="#ref-16">16</a>,<a href="#ref-17">17</a></sup> Deep long-read sequencing has previously resolved isoforms in aged human frontal cortex.<sup><a href="#ref-18">18</a></sup> The deposited 115-library catalogue contained two models with the 99-nt cassette retained and the 119-nt cassette skipped. They received 31 full-length assignments across 17 libraries (12 of 60 controls and five of 55 Alzheimer disease libraries). The 17 positive libraries spanned ten of 16 sequencing batches. The unique-assignment matrix supported the models in 28 libraries. These metrics overlap. The double-bypass combination had no model in the counting catalogue and therefore had no observable count. The human data support the splice configuration across samples. The fetal archive contains amplified cDNA grouped by cell barcode, and the human counts quantify assigned transcript models. The P25 hippocampal Ribo-STAMP matrices provided no row for any of the seven GENCODE M39 bypass models in any of three mice. Translation of these products remains unresolved. ([Figure 10](coding_transfer.pdf))

## Recurrence in individual brains and a test for the predicted peptide

An independent whole-brain PacBio study profiled 48 males aged 9.3–11.3 weeks, including 40 house mice and eight animals from two outgroup species.<sup><a href="#ref-19">19</a></sup> Both routes through the 99-nt cassette occurred at both aligned ends within 21 animals using the original ±50-nt windows. The same 21 met this criterion using PolyASite v2 intervals, and seven met it using the narrower v3 intervals. Among the 40 house mice, the corresponding counts were 19, 19 and five. The deposited sequences are clustered transcript consensuses. These counts measure how often all four structures were recovered within an individual.

The 119-nt cassette was retained in consensus records from all 48 animals. Its direct bypass had an exact eight-base sequence match on each side in 28 consensuses from 23 animals, including 19 of 40 house mice, four of four *Mus spretus* and zero of four *Mus spicilegus*. Twenty-six bypass consensuses also resolved the 99-nt cassette as retained. All 28 used the reference upstream acceptor. One contained the complete reference nucleotide sequence predicting the 382-amino-acid form. Allowing synonymous substitutions, 12 consensus sequences from ten animals encoded the exact 382-residue sequence followed by its stop codon.

In the recount3 reanalysis of GTEx short reads, 77 of 188 eligible frontal-cortex (BA9) donors had at least two uniquely mapped reads spanning the exact homologous bypass.<sup><a href="#ref-20">20</a></sup> The counts were 61 of 240 for the GTEx cortex label and 14 of 142 for hippocampus. Across 13 brain and spinal-cord regions, 239 of 377 eligible donors met the criterion in at least one region. Each donor contributed between one and 13 eligible regions (median six), giving donors different opportunities for detection. A short read crossing this junction establishes local exon skipping. Its association with the 99-nt exon or an RNA end requires longer molecules. ([Figure 11](individual_recurrence.pdf))

With local depth fixed at 20, one, two, three and five bypass reads identified 293, 239, 139 and 49 of 377 donors in at least one region, respectively. Within BA9 alone these counts were 112, 77, 51 and 17 of 188. Raising the depth floor to 40 while requiring two bypass reads yielded 73 of 157 BA9 donors and 216 of 332 across regions. The GTEx Portal v8 BA9 *G3BP2* median-junction response listed 31 annotated junctions. The two inclusion edges had median counts of 129 and 101. The exact bypass had no row in that response. The donor counts here come from recount3’s sample-level alignments.

Restricting the comparison to donors with eligible samples from both BA9 and hippocampus left 109 pairs. At least two bypass reads occurred in both regions for six donors, in BA9 alone for 44, in hippocampus alone for seven and in neither for 52. This corresponds to 45.9% of paired BA9 samples and 11.9% of paired hippocampal samples. BA9 had more local reads at both inclusion edges. At 20 reads per sample, the expected regional detection differences were 0.77 and 1.19 percentage points, depending on the edge. Both 95% intervals for the standardized detection difference included zero. Mean bypass fractions were higher in BA9 by 0.43 and 0.57 points, with both paired intervals above zero. These exploratory paired comparisons describe bulk tissue. Cell composition and developmental regulation remain unresolved.

| Inclusion edge by genomic position | Measurement | BA9 | Hippocampus | Paired difference (95% interval) |
|---|---|---:|---:|---:|
| Lower | Mean informative reads | 153.22 | 64.27 | 88.95 reads |
| Higher | Mean informative reads | 117.64 | 48.74 | 68.90 reads |
| Lower | Mean bypass fraction | 1.13% | 0.70% | 0.43 (0.074 to 0.771) |
| Higher | Mean bypass fraction | 1.55% | 0.97% | 0.57 (0.068 to 1.052) |
| Lower | Expected detection at 20 reads | 2.62% | 1.85% | 0.77 (−0.927 to 2.336) |
| Higher | Expected detection at 20 reads | 4.70% | 3.51% | 1.19 (−1.926 to 4.004) |

Differences are BA9 minus hippocampus with equal weight per donor. Differences in the fraction and detection rows are in percentage points, with donor-level 95% bootstrap intervals in parentheses. Differences were computed before rounding. For the depth-standardized rows, detection means at least two bypass reads in a draw of 20 informative reads without replacement.

Across four complete native-RNA runs from commercial mouse brain and liver RNA, 36 spliced primary alignments passed the mapping filters.<sup><a href="#ref-21">21</a></sup> Four reads resolved the 119-nt cassette with eight aligned bases on each side of both inclusion junctions. All four retained it. One also matched the reference sequence exactly at all four flanks. Relaxing the minimum aligned flank from eight to four bases increased retention calls to 14. Accepting the exact genomic gaps without an anchor minimum gave 28 retention calls and zero bypass calls. The four runs comprised three brain runs from two commercial lots and one liver run. They provide no individual-level developmental comparison.

A human peptide spanning the predicted new coding junction, EFFMTDYVSR, occurred only in five *G3BP2* translations in GENCODE v50. Three predict 381 residues and two predict 348. In PepCentric, 26 nominal peptide–spectrum matches yielded a sequence q-value of 0.0697 and zero accepted matches.<sup><a href="#ref-22">22</a></sup> The best nominal spectrum (CPTAC2_HCC, scan 11658) had E = 0.0194 for the bypass peptide. The open-search assignment NEDLNAEDVYSR had E = 4.92 × 10⁻¹⁵ for the same scan. The missed-cleavage bypass peptide and composition-matched shuffled junction control also gave zero accepted matches. A peptide spanning the retained sequence, EFFMSFGNVVELR, passed the same filters in 1,752 matches across 42 datasets. Those comparator hits included 35 matches in three brain-labelled datasets. The search spans heterogeneous tissues and protocols, and the two peptides differ in sequence and detectability. This survey provides no assay-specific upper bound on the abundance of either shortened protein.

## Discussion

At least three phenomena can generate an apparent switch between models with nested ends. A terminal change can redistribute coverage across their shared and extended regions. A cassette change can redistribute the informative splice reads. Cell populations with different cassette and end usage can change in abundance. Here, *Sema6a* illustrates unequal agreement across features, *Uggt1* illustrates denominator sensitivity, and *G3bp2* directly demonstrates the consequences of pooling libraries. At *G3bp2* the interval-overlap filter removes bulk terminal coverage, yet splice-chain–resolved alignments retain all four outcomes within every individual file. These are complementary tests of different claims.

Single-nucleus long reads from human brain have shown that apparent coupling between exon and poly(A) site usage in pooled data can weaken within defined cell types. Here the measured mixture is between hippocampal and muscle libraries. The within-file analysis resolves which combinations occur on single mouse RNAs, while the cell of origin remains unknown.<sup><a href="#ref-23">23</a></sup>

The six configurations with both routes at both aligned ends constitute a lower bound among the 17 selected configurations in the surveyed alignments. They do not measure biological independence or its prevalence across transcriptomes. A nonzero count can refute an exclusive two-model coupling under the alignment definition. Distal truncation, incomplete annotations and state-dependent sampling remain plausible explanations for apparent absence. Long-read protocol benchmarks have documented differences in transcript reconstruction and quantification across approaches, making agreement between distinct observation types particularly relevant here.<sup><a href="#ref-24">24</a></sup> A causal attribution of developmental DTU to cleavage or splicing would require a perturbation with direct measurements of both features. The three secondary examples with strong end correlations were ascertained by their timing and cannot supply an unbiased numerator.

Single-cell isoform studies in cerebellum and across postnatal brain regions have assigned full-length transcripts to individual cell types.<sup><a href="#ref-25">25</a>,<a href="#ref-26">26</a></sup> Spatial long reads also reveal layer-specific changes in exon and poly(A)-site usage during cortical development, and human single-cell data show cell-type-specific variation in polyadenylation.<sup><a href="#ref-27">27</a>,<a href="#ref-28">28</a></sup> These results identify a biological source of variation that remains pooled within each hippocampal or muscle library here. An independent mouse hippocampal study measured ribosome association at isoform resolution, illustrating the additional measurement needed to evaluate translation of the two shorter coding sequences.<sup><a href="#ref-29">29</a></sup>

Known G3BP2 isoforms can differ in SUMOylation.<sup><a href="#ref-30">30</a></sup> In a cell model of endoplasmic reticulum stress, the established G3BP2A and G3BP2B isoforms also differed in their effects on translation.<sup><a href="#ref-31">31</a></sup> Those experiments provide reference isoforms against which the predicted shortened products could be tested. Translation and biochemical activity of the shortened products remain unmeasured.

## Methods and reproducibility

**Data and code availability.** The [source tables](https://github.com/Kohze/developmental-terminal-exon-dtu/tree/a2d2b596ef7f99b44fd22aa7102a53195a6d9c2b/output/manuscripts/Terminal_exon_DTU/source_data), [analysis scripts](https://github.com/Kohze/developmental-terminal-exon-dtu/tree/a2d2b596ef7f99b44fd22aa7102a53195a6d9c2b/output/manuscripts/Terminal_exon_DTU/code) and [reproduction guide](https://github.com/Kohze/developmental-terminal-exon-dtu/blob/a2d2b596ef7f99b44fd22aa7102a53195a6d9c2b/output/manuscripts/Terminal_exon_DTU/README.md) are available at <https://github.com/Kohze/developmental-terminal-exon-dtu>.

Transcript-level DTU methods estimate changes in relative isoform abundance. Their estimates depend on which isoforms enter the analysis and on uncertainty in assigning reads to transcripts.<sup><a href="#ref-32">32</a>,<a href="#ref-33">33</a>,<a href="#ref-34">34</a></sup> Exon-usage tests and local splice graphs instead quantify evidence at exons or junctions.<sup><a href="#ref-35">35</a>,<a href="#ref-36">36</a></sup> We use these distinctions to define the unit of evidence at each stage. The screen selects a pair of transcript models, the splice test requires junction-spanning reads, and the joint test requires both features on the same RNA.

**Animal and donor recurrence.** We extracted the *G3bp2* interval from all 48 GRCm39 whole-brain consensus BAMs (PRJEB54000) and required primary spliced alignments with MAPQ ≥30. We required eight adjacent aligned bases on each side of the direct bypass or of both inclusion junctions. For the end comparison, the first genomic intron had to begin at the shared terminal exon boundary. The UCSC mm10-to-mm39 chain mapped each original end interval within a single ungapped block. A second analysis used the uniquely mapping brain junction matrix from recount3. Within each GTEx region, we selected the lexicographically first specimen and run identifier per donor before examining counts. Local depth was the bypass count plus the smaller of the two inclusion-edge counts. We required local depth ≥20 and at least two direct bypass reads. The donor count across regions takes each donor once. For the exploratory paired BA9–hippocampus comparison, we required both samples from a donor to meet the same local-depth threshold. At each genomic inclusion edge, its count plus the bypass count defined informative depth. We averaged the bypass fraction and the within-donor difference with one vote per donor. At each edge we calculated the exact hypergeometric probability of drawing at least two bypass reads in 20 draws without replacement from each observed sample, then averaged those probabilities across the same donors. We calculated 95% percentile intervals by resampling the 109 donor pairs with replacement 50,000 times. Each draw preserved both regions, both inclusion edges and both measurements for every selected donor.

**Native RNA and peptide searches.** We aligned four complete mouse nanopore direct-RNA FASTQs to the GRCm38 primary assembly using minimap2 2.26 in forward-transcript splice mode with a 14-base minimizer k-mer. We checked ENA archive sizes, MD5 values and aligned input totals. Commercial RNA lots supply the biological material for these runs. For human protein evidence, we scanned the complete GENCODE v50 translation FASTA for the junction sequence and queried the PepCentric enzymatic index. We applied the same PepCentric q, p and E filters of 0.01 to the target, comparison and control searches, then examined competing assignments for nominal bypass spectra.

**Independent coding checks.** We searched all 444,615 E14.5 cortical PacBio records in both orientations for 30-base signatures spanning each splice junction (15 bases per side). Both inclusion edges or the direct bypass had to occur on one record. We aligned all three archives to the GRCm38 primary assembly with minimap2 2.26 in splice:hq mode. A primary alignment with MAPQ ≥30 and eight aligned bases on each side had to confirm each called junction. We tested the six-base acceptor identified in the neuronal record on every eligible ENCODE alignment, searching the full query sequence for each predicted start-to-stop string. The postnatal barcode–UMI analysis required all three choices on the same record before deduplication. The human analysis classified every deposited *G3BP2* transcript by its GRCh38 exon coordinates, including models that resolved neither choice. We summed full-length and unique assignments separately by library. An unrepresented configuration cannot be scored. The donor-group tallies describe coverage only.

For the two-cassette analysis we required at least eight contiguous aligned bases on either side of the direct bypass or of both inclusion gaps. We checked the nucleotide sequence on both sides of the 119-nt bypass and scanned each junction-resolved BAM query for an exact match to the full coding sequence reconstructed from M21 transcript ENSMUST00000164378.7, with each combination of exon deletions. The denominator for each complete coding match includes all reads resolving the two junction choices. An incompletely sequenced RNA can therefore fail this test. For the endpoint screen, we assigned the final aligned genomic base to each overlapping minus-strand PolyASite BED interval in GRCm38 chr5:92,051,500–92,055,053 (zero-based, half-open). For the middle-versus-proximal comparison we tabulated inclusion and bypass at each interval by file, retained zero cells, and calculated a common Mantel–Haenszel odds ratio with a log-scale 95% interval. The interval quantifies read-level sampling uncertainty conditional on these files. The two atlas versions classify the same reads. The [GENCODE M39 locus](https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm39&position=chr5%3A92202913-92204127) was checked separately on GRCm39.<sup><a href="#ref-37">37</a></sup>

GENCODE transcript models and curated RefSeq records provide complementary transcript annotations.<sup><a href="#ref-37">37</a>,<a href="#ref-38">38</a></sup> Long-read benchmarking and the SQANTI studies document incomplete transcript coverage and alignment or priming artefacts during isoform reconstruction.<sup><a href="#ref-24">24</a>,<a href="#ref-39">39</a>,<a href="#ref-40">40</a></sup> Oligo(dT) priming within an A-rich sequence can generate an apparent transcript end.<sup><a href="#ref-41">41</a></sup> For this reason, we compare aligned ends with independently mapped cleavage clusters. Dedicated 3′-end sequencing resolves cleavage regions across tissues and species.<sup><a href="#ref-42">42</a>,<a href="#ref-43">43</a></sup> The bulk and single-cell PolyASite atlases provide the two interval definitions used here.<sup><a href="#ref-11">11</a>,<a href="#ref-12">12</a></sup>

Coordinates are GENCODE mouse M21 on GRCm38. Exons were converted from one-based closed to zero-based half-open intervals. Distances were calculated in transcript orientation. Common and extended windows were trimmed at each edge by the smaller of 75 nt and 10% of window length. Exact coverage was averaged across bases, filling absent signal with zero. Ratios were formed only for positive common coverage. Opposite-strand signal tracks were excluded. Junctions used inclusion divided by inclusion plus direct bypass on each anchor, oriented to the route predicted in the distal transcript model. Per-library primary filters required gene TPM ≥1 and ≥20 informative reads on each anchor. An age mean required two eligible specimens, and comparisons used adjacent age codes within the same tissue. We report Spearman coefficients and retain sensitivity results in the code.

BAM analysis accepted primary mapped records with mapping quality ≥30, excluding secondary and supplementary alignments, duplicates and failed quality checks.<sup><a href="#ref-44">44</a></sup> Both inclusion gaps or the direct bypass required at least eight adjacent aligned bases on each side. The terminal splice boundary had to agree exactly, and the strand-oriented aligned end had to fall within 50 nt of the annotated end. Sequence orientation was taken from the event; this pipeline does not require independent transcript-strand tags. A terminal soft clip of at least ten bases, at least eight of the adjacent ten consistent with poly(A/T), was a separate sensitivity check. File-specific counts were assessed before pooling. The stratified odds ratio preserves the within-file comparisons in the Mantel–Haenszel analysis.<sup><a href="#ref-45">45</a></sup> [ENCODE gastrocnemius](https://www.encodeproject.org/experiments/ENCSR734WEK/) · [ENCODE hippocampus](https://www.encodeproject.org/experiments/ENCSR926OGQ/) · [AllInfo archive](https://data.nemoarchive.org/biccn/grant/rf1_tilgner/tilgner/transcriptome/scell/oxford_nanopore/mouse/processed/other/)

**Developmental junctions at the 99-nt cassette.** We matched the mouse cassette by chromosome, strand and both exon boundaries (GRCm38 chr5:92,063,337–92,063,435, minus strand, one-based inclusive). Its human ortholog spans GRCh37 chr4:76,579,167–76,579,265 on the minus strand. Both atlas brain trajectories were classified as increasing, with adjusted P below 0.05 in each species. For the ENCODE neural-tube comparison, we divided the reads supporting each inclusion junction by those reads plus the reads spanning the direct bypass, then gave each biosample equal weight. The two boundary percentages share the bypass denominator. The atlas and ENCODE comparisons cover different tissues and developmental intervals. [E11.5 experiment](https://www.encodeproject.org/experiments/ENCSR337FYI/) · [E15.5 experiment](https://www.encodeproject.org/experiments/ENCSR004XCU/)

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

1. <span id="ref-1"></span>Wang ET, Sandberg R, Luo S et al. Alternative isoform regulation in human tissue transcriptomes. *Nature* **456**, 470–476 (2008). [DOI](https://doi.org/10.1038/nature07509)

2. <span id="ref-2"></span>Merkin J, Russell C, Chen P, Burge CB. Evolutionary Dynamics of Gene and Isoform Regulation in Mammalian Tissues. *Science* **338**, 1593–1599 (2012). [DOI](https://doi.org/10.1126/science.1228186)

3. <span id="ref-3"></span>Mazin PV, Khaitovich P, Cardoso-Moreira M, Kaessmann H. Alternative splicing during mammalian organ development. *Nature Genetics* **53**, 925–934 (2021). [DOI](https://doi.org/10.1038/s41588-021-00851-w)

4. <span id="ref-4"></span>Ji Z, Lee JY, Pan Z, Jiang B, Tian B. Progressive lengthening of 3′ untranslated regions of mRNAs by alternative polyadenylation during mouse embryonic development. *Proceedings of the National Academy of Sciences* **106**, 7028–7033 (2009). [DOI](https://doi.org/10.1073/pnas.0900028106)

5. <span id="ref-5"></span>Miura P, Shenker S, Andreu-Agullo C, Westholm JO, Lai EC. Widespread and extensive lengthening of 3′ UTRs in the mammalian brain. *Genome Research* **23**, 812–825 (2013). [DOI](https://doi.org/10.1101/gr.146886.112)

6. <span id="ref-6"></span>Pal S, Gupta R, Kim H et al. Alternative transcription exceeds alternative splicing in generating the transcriptome diversity of cerebellar development. *Genome Research* **21**, 1260–1272 (2011). [DOI](https://doi.org/10.1101/gr.120535.111)

7. <span id="ref-7"></span>Reese F, Williams B, Balderrama-Gutierrez G et al. The ENCODE4 long-read RNA-seq collection reveals distinct classes of transcript structure diversity. *bioRxiv (preprint)* (2023). [DOI](https://doi.org/10.1101/2023.05.15.540865)

8. <span id="ref-8"></span>Kennedy D, French J, Guitard E, Ru K, Tocque B, Mattick J. Characterization of G3BPs: Tissue specific expression, chromosomal localisation and rasGAP120 binding studies. *Journal of Cellular Biochemistry* **84**, 173–187 (2002). [DOI](https://doi.org/10.1002/jcb.1277)

9. <span id="ref-9"></span>Harb K, Richter M, Neelagandan N et al. Pum2 and TDP-43 refine area-specific cytoarchitecture post-mitotically and modulate translation of Sox5, Bcl11b, and Rorb mRNAs in developing mouse neocortex. *eLife* **11**, e55199 (2022). [DOI](https://doi.org/10.7554/elife.55199)

10. <span id="ref-10"></span>Joglekar A, Hu W, Zhang B et al. Single-cell long-read sequencing-based mapping reveals specialized splicing patterns in developing and adult mouse and human brain. *Nature Neuroscience* **27**, 1051–1063 (2024). [DOI](https://doi.org/10.1038/s41593-024-01616-4)

11. <span id="ref-11"></span>Herrmann CJ, Schmidt R, Kanitz A, Artimo P, Gruber AJ, Zavolan M. PolyASite 2.0: a consolidated atlas of polyadenylation sites from 3′ end sequencing. *Nucleic Acids Research* **48**, D174–D179 (2020). [DOI](https://doi.org/10.1093/nar/gkz918)

12. <span id="ref-12"></span>Moon Y, Herrmann CJ, Mironov A, Zavolan M. PolyASite v3.0: a multi-species atlas of polyadenylation sites inferred from single-cell RNA-sequencing data. *Nucleic Acids Research* **53**, D197–D204 (2025). [DOI](https://doi.org/10.1093/nar/gkae1043)

13. <span id="ref-13"></span>Ruan X, Hu K, Yang Y et al. Cell-Type–Specific Splicing of Transcription Regulators and Ptbp1 by Rbfox1/2/3 in the Developing Neocortex. *The Journal of Neuroscience* **45**, e0822242024 (2025). [DOI](https://doi.org/10.1523/jneurosci.0822-24.2024)

14. <span id="ref-14"></span>Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018). [DOI](https://doi.org/10.1093/bioinformatics/bty191)

15. <span id="ref-15"></span>The UniProt Consortium, Bateman A, Martin MJ et al. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* **53**, D609–D617 (2025). [DOI](https://doi.org/10.1093/nar/gkae1010)

16. <span id="ref-16"></span>Aguzzoli Heberle B, Ebbert M. Alzheimer's Disease Long-Read RNAseq Website Data for Download. *Zenodo dataset* (2025). [DOI](https://doi.org/10.5281/ZENODO.17583562)

17. <span id="ref-17"></span>Chen Y, Sim A, Wan YK et al. Context-aware transcript quantification from long-read RNA-seq data with Bambu. *Nature Methods* **20**, 1187–1195 (2023). [DOI](https://doi.org/10.1038/s41592-023-01908-w)

18. <span id="ref-18"></span>Aguzzoli Heberle B, Brandon JA, Page ML et al. Mapping medically relevant RNA isoform diversity in the aged human frontal cortex with deep long-read RNA-seq. *Nature Biotechnology* **43**, 635–646 (2025). [DOI](https://doi.org/10.1038/s41587-024-02245-9)

19. <span id="ref-19"></span>Zhang W, Guenther A, Gao Y et al. Full-length RNA transcript sequencing traces brain isoform diversity in house mouse natural populations. *Genome Research* **34**, 2118–2132 (2024). [DOI](https://doi.org/10.1101/gr.279166.124)

20. <span id="ref-20"></span>Wilks C, Zheng SC, Chen FY et al. recount3: summaries and queries for large-scale RNA-seq expression and splicing. *Genome Biology* **22**, 323 (2021). [DOI](https://doi.org/10.1186/s13059-021-02533-6)

21. <span id="ref-21"></span>Sessegolo C, Cruaud C, Da Silva C et al. Transcriptome profiling of mouse samples using nanopore sequencing of cDNA and RNA molecules. *Scientific Reports* **9**, 14908 (2019). [DOI](https://doi.org/10.1038/s41598-019-51470-9)

22. <span id="ref-22"></span>Yu F, Kong AT, Hsiao Y, Nesvizhskii AI. PepCentric Enables Fast Repository-Scale Proteogenomics Searches. *bioRxiv (preprint)* (2025). [DOI](https://doi.org/10.1101/2025.02.24.639867)

23. <span id="ref-23"></span>Hardwick SA, Hu W, Joglekar A et al. Single-nuclei isoform RNA sequencing unlocks barcoded exon connectivity in frozen brain tissue. *Nature Biotechnology* **40**, 1082–1092 (2022). [DOI](https://doi.org/10.1038/s41587-022-01231-3)

24. <span id="ref-24"></span>Pardo-Palacios FJ, Wang D, Reese F et al. Systematic assessment of long-read RNA-seq methods for transcript identification and quantification. *Nature Methods* **21**, 1349–1363 (2024). [DOI](https://doi.org/10.1038/s41592-024-02298-3)

25. <span id="ref-25"></span>Gupta I, Collier PG, Haase B et al. Single-cell isoform RNA sequencing characterizes isoforms in thousands of cerebellar cells. *Nature Biotechnology* **36**, 1197–1202 (2018). [DOI](https://doi.org/10.1038/nbt.4259)

26. <span id="ref-26"></span>Joglekar A, Prjibelski A, Mahfouz A et al. A spatially resolved brain region- and cell type-specific isoform atlas of the postnatal mouse brain. *Nature Communications* **12**, 463 (2021). [DOI](https://doi.org/10.1038/s41467-020-20343-5)

27. <span id="ref-27"></span>Foord C, Prjibelski AD, Hu W et al. A spatial long-read approach at near-single-cell resolution reveals developmental regulation of splicing and polyadenylation sites in distinct cortical layers and cell types. *Nature Communications* **16**, 8093 (2025). [DOI](https://doi.org/10.1038/s41467-025-63301-9)

28. <span id="ref-28"></span>Nan J, Boix CA, Shi S et al. Single-cell profiling and genetic regulation of alternative polyadenylation in the human brain. *Nature Genetics* **58**, 2819–2831 (2026). [DOI](https://doi.org/10.1038/s41588-026-02758-w)

29. <span id="ref-29"></span>Sison SL, Zampa F, Kofman ER et al. Single-cell and isoform-specific translational profiling of the mouse brain. *Nature* **652**, 965–977 (2026). [DOI](https://doi.org/10.1038/s41586-026-10118-1)

30. <span id="ref-30"></span>Wang YE, Guliyev J, Ihn SSJ et al. RanBP2-dependent SUMOylation of G3BP2 inhibits formation, and promotes disassembly, of stress granules. *Molecular Biology of the Cell* **37**, ar69 (2026). [DOI](https://doi.org/10.1091/mbc.e25-03-0135)

31. <span id="ref-31"></span>Liboy-Lugo JM, Espinoza CA, Sheu-Gruttadauria J et al. G3BP isoforms differentially affect stress granule assembly and gene expression during cellular stress. *Molecular Biology of the Cell* **35**, ar140 (2024). [DOI](https://doi.org/10.1091/mbc.E24-02-0062)

32. <span id="ref-32"></span>Papastamoulis P, Rattray M. Bayesian estimation of differential transcript usage from RNA-seq data. *Statistical Applications in Genetics and Molecular Biology* **16** (2017). [DOI](https://doi.org/10.1515/sagmb-2017-0005)

33. <span id="ref-33"></span>Soneson C, Matthes KL, Nowicka M, Law CW, Robinson MD. Isoform prefiltering improves performance of count-based methods for analysis of differential transcript usage. *Genome Biology* **17**, 12 (2016). [DOI](https://doi.org/10.1186/s13059-015-0862-3)

34. <span id="ref-34"></span>Pimentel H, Bray NL, Puente S, Melsted P, Pachter L. Differential analysis of RNA-seq incorporating quantification uncertainty. *Nature Methods* **14**, 687–690 (2017). [DOI](https://doi.org/10.1038/nmeth.4324)

35. <span id="ref-35"></span>Anders S, Reyes A, Huber W. Detecting differential usage of exons from RNA-seq data. *Genome Research* **22**, 2008–2017 (2012). [DOI](https://doi.org/10.1101/gr.133744.111)

36. <span id="ref-36"></span>Vaquero-Garcia J, Barrera A, Gazzara MR et al. A new view of transcriptome complexity and regulation through the lens of local splicing variations. *eLife* **5**, e11752 (2016). [DOI](https://doi.org/10.7554/elife.11752)

37. <span id="ref-37"></span>Frankish A, Diekhans M, Jungreis I et al. GENCODE 2021. *Nucleic Acids Research* **49**, D916–D923 (2021). [DOI](https://doi.org/10.1093/nar/gkaa1087)

38. <span id="ref-38"></span>O'Leary NA, Wright MW, Brister JR et al. Reference sequence (RefSeq) database at NCBI: current status, taxonomic expansion, and functional annotation. *Nucleic Acids Research* **44**, D733–D745 (2016). [DOI](https://doi.org/10.1093/nar/gkv1189)

39. <span id="ref-39"></span>Tardaguila M, de la Fuente L, Marti C et al. SQANTI: extensive characterization of long-read transcript sequences for quality control in full-length transcriptome identification and quantification. *Genome Research* **28**, 396–411 (2018). [DOI](https://doi.org/10.1101/gr.222976.117)

40. <span id="ref-40"></span>Pardo-Palacios FJ, Arzalluz-Luque A, Kondratova L et al. SQANTI3: curation of long-read transcriptomes for accurate identification of known and novel isoforms. *Nature Methods* **21**, 793–797 (2024). [DOI](https://doi.org/10.1038/s41592-024-02229-2)

41. <span id="ref-41"></span>Nam DK, Lee S, Zhou G et al. Oligo(dT) primer generates a high frequency of truncated cDNAs through internal poly(A) priming during reverse transcription. *Proceedings of the National Academy of Sciences* **99**, 6152–6156 (2002). [DOI](https://doi.org/10.1073/pnas.092140899)

42. <span id="ref-42"></span>Derti A, Garrett-Engele P, MacIsaac KD et al. A quantitative atlas of polyadenylation in five mammals. *Genome Research* **22**, 1173–1183 (2012). [DOI](https://doi.org/10.1101/gr.132563.111)

43. <span id="ref-43"></span>Hoque M, Ji Z, Zheng D et al. Analysis of alternative cleavage and polyadenylation by 3′ region extraction and deep sequencing. *Nature Methods* **10**, 133–139 (2013). [DOI](https://doi.org/10.1038/nmeth.2288)

44. <span id="ref-44"></span>Li H, Handsaker B, Wysoker A et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* **25**, 2078–2079 (2009). [DOI](https://doi.org/10.1093/bioinformatics/btp352)

45. <span id="ref-45"></span>Mantel N, Haenszel W. Statistical Aspects of the Analysis of Data From Retrospective Studies of Disease. *JNCI: Journal of the National Cancer Institute* **22**, 719–748 (1959). [DOI](https://doi.org/10.1093/jnci/22.4.719)
