# ggjbrowse

> [!CAUTION] Very early results from work in progress!

Genome browser tracks as ggplot2 layers.

- **In:** a region of a BAM, CRAM, GFF3, GTF, BED, BigBed, BigWig or VCF, or two
  regions a PAF aligns.
- **Out:** the tables [JBrowse 2](https://jbrowse.org)'s displays draw from, run
  in V8, in their colors.
- **Also:** reads CRAM, which Rsamtools cannot, and needs no Bioconductor
  packages.
- **Drawn with:** a geom per table, so a figure is an ordinary ggplot;
  `autoplot()` composes a track.

```r
# install.packages("pak")
pak::pak("GMOD/ggjbrowse")
```

pak also installs the Bioconductor packages some examples use (GenomicRanges,
VariantAnnotation). Running it again takes in the latest bundled
`@jbrowse/tables`, which a daily job moves to each release once R CMD check
passes.

## Gallery

- Every figure is drawn from data installed with the package, by `jb2export`
  (left) and ggjbrowse (right).
- A title links to the figure's R and `jb2export` recipes in
  [docs/gallery.md](docs/gallery.md).

<!-- gallery -->
<table>
<tr><th width="50%">JBrowse</th><th width="50%">R</th></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#genes_and_reads">GENCODE genes over direct RNA reads</a></b> <code>chr12:6,534,201-6,538,700</code></td></tr>
<tr><td width="50%"><img src="gallery/genes_and_reads-jbrowse.webp" alt="GENCODE genes over direct RNA reads in JBrowse. Junction arcs above the coverage band join each splice, and the reads split at every intron." width="100%"></td><td width="50%"><img src="gallery/genes_and_reads-r.webp" alt="GENCODE genes over direct RNA reads drawn by ggjbrowse. Junction arcs above the coverage band join each splice, and the reads split at every intron." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#long_reads_sv">COLO829 der(3) split reads followed through their chr12 and chr10 inserts</a></b> <code>chr3:25,358,500-25,359,800 chr12:72,272,950-72,273,450 chr10:58,717,300-58,717,800</code></td></tr>
<tr><td width="50%"><img src="gallery/long_reads_sv-jbrowse.webp" alt="COLO829 der(3) split reads followed through their chr12 and chr10 inserts in JBrowse. Read left to right as each molecule runs: forward on chr3 to the first breakpoint, through 183 bp of chr12 and 199 bp of chr10, then back onto chr3 reversed from the second breakpoint, so the aggregate arcs over the coverage close one loop. Each chr3 fold-back takes two rows colored by strand, and coverage on chr3 steps down at each breakpoint while on chr12 and chr10 it rises only over the inserted piece." width="100%"></td><td width="50%"><img src="gallery/long_reads_sv-r.webp" alt="COLO829 der(3) split reads followed through their chr12 and chr10 inserts drawn by ggjbrowse. Read left to right as each molecule runs: forward on chr3 to the first breakpoint, through 183 bp of chr12 and 199 bp of chr10, then back onto chr3 reversed from the second breakpoint, so the aggregate arcs over the coverage close one loop. Each chr3 fold-back takes two rows colored by strand, and coverage on chr3 steps down at each breakpoint while on chr12 and chr10 it rises only over the inserted piece." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#deletion">Reads sorted by the base at the center, over a somatic deletion</a></b> <code>chr10:122,831,700-122,840,800</code></td></tr>
<tr><td width="50%"><img src="gallery/deletion-jbrowse.webp" alt="Reads sorted by the base at the center, over a somatic deletion in JBrowse. Coverage halves across the deletion, and the reads sorted to the top span it with dark deletion bars, each labelled with its length." width="100%"></td><td width="50%"><img src="gallery/deletion-r.webp" alt="Reads sorted by the base at the center, over a somatic deletion drawn by ggjbrowse. Coverage halves across the deletion, and the reads sorted to the top span it with dark deletion bars, each labelled with its length." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#compact_reads">Compact reads over the same deletion</a></b> <code>chr10:122,831,700-122,840,800</code></td></tr>
<tr><td width="50%"><img src="gallery/compact_reads-jbrowse.webp" alt="Compact reads over the same deletion in JBrowse. Sorted by the base at the center, at 3 pixels a row the pileup takes far less height, the deletion's dark bars banded through it." width="100%"></td><td width="50%"><img src="gallery/compact_reads-r.webp" alt="Compact reads over the same deletion drawn by ggjbrowse. Sorted by the base at the center, at 3 pixels a row the pileup takes far less height, the deletion's dark bars banded through it." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#base_zoom">Base-level zoom at the deletion's left edge</a></b> <code>chr10:122,835,300-122,835,420</code></td></tr>
<tr><td width="50%"><img src="gallery/base_zoom-jbrowse.webp" alt="Base-level zoom at the deletion's left edge in JBrowse. At 120 bp the pileup writes out each mismatch's base, and every read sorted to the top carries a G a few bases before its deletion." width="100%"></td><td width="50%"><img src="gallery/base_zoom-r.webp" alt="Base-level zoom at the deletion's left edge drawn by ggjbrowse. At 120 bp the pileup writes out each mismatch's base, and every read sorted to the top carries a G a few bases before its deletion." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#inversion">Split reads chained across an inversion, with their arcs</a></b> <code>chr1:197,786,900-197,789,700</code></td></tr>
<tr><td width="50%"><img src="gallery/inversion-jbrowse.webp" alt="Split reads chained across an inversion, with their arcs in JBrowse. The split reads, in their own section above the unsplit ones, color each segment by its own strand, light red forward and blue reverse, so each read flips to the other color between the two breakpoints, where inversion-type arcs join its segments." width="100%"></td><td width="50%"><img src="gallery/inversion-r.webp" alt="Split reads chained across an inversion, with their arcs drawn by ggjbrowse. The split reads, in their own section above the unsplit ones, color each segment by its own strand, light red forward and blue reverse, so each read flips to the other color between the two breakpoints, where inversion-type arcs join its segments." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#methylation">CpG methylation from MM/ML tags</a></b> <code>20:10,001-22,000</code></td></tr>
<tr><td width="50%"><img src="gallery/methylation-jbrowse.webp" alt="CpG methylation from MM/ML tags in JBrowse. Each read's 5mC calls in red where methylated and blue where not." width="100%"></td><td width="50%"><img src="gallery/methylation-r.webp" alt="CpG methylation from MM/ML tags drawn by ggjbrowse. Each read's 5mC calls in red where methylated and blue where not." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#bisulfite">CHH methylation from bisulfite reads</a></b> <code>NC_003070.9:4,398,001-4,412,000</code></td></tr>
<tr><td width="50%"><img src="gallery/bisulfite-jbrowse.webp" alt="CHH methylation from bisulfite reads in JBrowse. RefSeq genes and RepeatMasker over MethylDackel's three context bigWigs and each read's methylated CHH cytosines in red: CHH is dense over the LTR/Copia element on the right and rare over the gene on the left, which carries CpG methylation only." width="100%"></td><td width="50%"><img src="gallery/bisulfite-r.webp" alt="CHH methylation from bisulfite reads drawn by ggjbrowse. RefSeq genes and RepeatMasker over MethylDackel's three context bigWigs and each read's methylated CHH cytosines in red: CHH is dense over the LTR/Copia element on the right and rare over the gene on the left, which carries CpG methylation only." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#dnase_rows">DNase in twelve cell lines over the beta-globin locus</a></b> <code>chr11:5,270,001-5,320,000</code></td></tr>
<tr><td width="50%"><img src="gallery/dnase_rows-jbrowse.webp" alt="DNase in twelve cell lines over the beta-globin locus in JBrowse. Most lines share one peak near 5,281,000, and K562 alone shows several more to either side." width="100%"></td><td width="50%"><img src="gallery/dnase_rows-r.webp" alt="DNase in twelve cell lines over the beta-globin locus drawn by ggjbrowse. Most lines share one peak near 5,281,000, and K562 alone shows several more to either side." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#dnase_clustered">DNase in twelve cell lines as density, clustered by signal</a></b> <code>chr11:5,270,001-5,320,000</code></td></tr>
<tr><td width="50%"><img src="gallery/dnase_clustered-jbrowse.webp" alt="DNase in twelve cell lines as density, clustered by signal in JBrowse. K562 splits off alone from the other eleven lines." width="100%"></td><td width="50%"><img src="gallery/dnase_clustered-r.webp" alt="DNase in twelve cell lines as density, clustered by signal drawn by ggjbrowse. K562 splits off alone from the other eleven lines." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#conservation">phyloP conservation across GAPDH as bars, a line and density</a></b> <code>chr12:6,534,201-6,538,700</code></td></tr>
<tr><td width="50%"><img src="gallery/conservation-jbrowse.webp" alt="phyloP conservation across GAPDH as bars, a line and density in JBrowse. The exons stand out as runs of high scores in bars, in a mean line over its min-max band, and in a density strip." width="100%"></td><td width="50%"><img src="gallery/conservation-r.webp" alt="phyloP conservation across GAPDH as bars, a line and density drawn by ggjbrowse. The exons stand out as runs of high scores in bars, in a mean line over its min-max band, and in a density strip." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#two_regions">Genes, conservation and strand-colored reads over two regions end to end</a></b> <code>chr12:6,534,201-6,535,700 chr12:6,537,201-6,538,700</code></td></tr>
<tr><td width="50%"><img src="gallery/two_regions-jbrowse.webp" alt="Genes, conservation and strand-colored reads over two regions end to end in JBrowse. A grey divider separates the two loci, and each tick gives a position in its own region." width="100%"></td><td width="50%"><img src="gallery/two_regions-r.webp" alt="Genes, conservation and strand-colored reads over two regions end to end drawn by ggjbrowse. A grey divider separates the two loci, and each tick gives a position in its own region." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#amino_acids">Amino acids over GAPDH's first coding exons, read in frame across the intron</a></b> <code>chr12:6,534,811-6,534,880 chr12:6,536,476-6,536,545</code></td></tr>
<tr><td width="50%"><img src="gallery/amino_acids-jbrowse.webp" alt="Amino acids over GAPDH's first coding exons, read in frame across the intron in JBrowse. GAPDH's coding transcripts open MGKVKVGVNG, the last codon split by the intron and lettered red on each side, the frame running on in the next exon." width="100%"></td><td width="50%"><img src="gallery/amino_acids-r.webp" alt="Amino acids over GAPDH's first coding exons, read in frame across the intron drawn by ggjbrowse. GAPDH's coding transcripts open MGKVKVGVNG, the last codon split by the intron and lettered red on each side, the frame running on in the next exon." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#variants_by_population">100 people's genotypes across DCST2 (GRCh37), colored by superpopulation</a></b> <code>1:155,000,001-155,050,000</code></td></tr>
<tr><td width="50%"><img src="gallery/variants_by_population-jbrowse.webp" alt="100 people's genotypes across DCST2 (GRCh37), colored by superpopulation in JBrowse. 20 people from each superpopulation genotyped at 249 variants, a column per record, the East Asians homozygous for the alt allele at many of the first 40." width="100%"></td><td width="50%"><img src="gallery/variants_by_population-r.webp" alt="100 people's genotypes across DCST2 (GRCh37), colored by superpopulation drawn by ggjbrowse. 20 people from each superpopulation genotyped at 249 variants, a column per record, the East Asians homozygous for the alt allele at many of the first 40." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#variants_clustered">100 people's genotypes across DCST2 clustered, the tree beside the rows</a></b> <code>1:155,000,001-155,050,000</code></td></tr>
<tr><td width="50%"><img src="gallery/variants_clustered-jbrowse.webp" alt="100 people's genotypes across DCST2 clustered, the tree beside the rows in JBrowse. Most East Asians gather near the top, the Africans and Europeans further down." width="100%"></td><td width="50%"><img src="gallery/variants_clustered-r.webp" alt="100 people's genotypes across DCST2 clustered, the tree beside the rows drawn by ggjbrowse. Most East Asians gather near the top, the Africans and Europeans further down." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#variants_banded">100 people's genotypes across DCST2 in a band per superpopulation, each band clustered</a></b> <code>1:155,000,001-155,050,000</code></td></tr>
<tr><td width="50%"><img src="gallery/variants_banded-jbrowse.webp" alt="100 people's genotypes across DCST2 in a band per superpopulation, each band clustered in JBrowse. Each superpopulation clusters apart in its own band, and the records crowding a pixel fade by how many share it." width="100%"></td><td width="50%"><img src="gallery/variants_banded-r.webp" alt="100 people's genotypes across DCST2 in a band per superpopulation, each band clustered drawn by ggjbrowse. Each superpopulation clusters apart in its own band, and the records crowding a pixel fade by how many share it." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#collapsed_introns">GAPDH's nine exons side by side, with the junctions between them as arcs</a></b> <code>ENST00000229239.10's exons, each padded by 20 bp</code></td></tr>
<tr><td width="50%"><img src="gallery/collapsed_introns-jbrowse.webp" alt="GAPDH's nine exons side by side, with the junctions between them as arcs in JBrowse. An arc over the coverage joins each pair of exons, and the direct RNA reads run across." width="100%"></td><td width="50%"><img src="gallery/collapsed_introns-r.webp" alt="GAPDH's nine exons side by side, with the junctions between them as arcs drawn by ggjbrowse. An arc over the coverage joins each pair of exons, and the direct RNA reads run across." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#inversion_synteny">HG002's maternal chr8 over its paternal copy at 8p23.1</a></b> <code>chr8_MATERNAL:5,250,001-14,250,000 chr8_PATERNAL:5,250,001-14,250,000</code></td></tr>
<tr><td width="50%"><img src="gallery/inversion_synteny-jbrowse.webp" alt="HG002's maternal chr8 over its paternal copy at 8p23.1 in JBrowse. Forward blocks in tomato flank the 4 Mb inversion, whose reverse ribbon crosses in blue." width="100%"></td><td width="50%"><img src="gallery/inversion_synteny-r.webp" alt="HG002's maternal chr8 over its paternal copy at 8p23.1 drawn by ggjbrowse. Forward blocks in tomato flank the 4 Mb inversion, whose reverse ribbon crosses in blue." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#inversion_dotplot">HG002's maternal chr8 against its paternal copy as a dotplot</a></b> <code>chr8_MATERNAL chr8_PATERNAL</code></td></tr>
<tr><td width="50%"><img src="gallery/inversion_dotplot-jbrowse.webp" alt="HG002's maternal chr8 against its paternal copy as a dotplot in JBrowse. One forward diagonal runs the length of chr8, broken only by the inversion's short reverse segment near 10 Mb." width="100%"></td><td width="50%"><img src="gallery/inversion_dotplot-r.webp" alt="HG002's maternal chr8 against its paternal copy as a dotplot drawn by ggjbrowse. One forward diagonal runs the length of chr8, broken only by the inversion's short reverse segment near 10 Mb." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#whole_genome">Peach against grape, every chromosome</a></b> <code>whole genome</code></td></tr>
<tr><td width="50%"><img src="gallery/whole_genome-jbrowse.webp" alt="Peach against grape, every chromosome in JBrowse. Short diagonal runs scatter over most pairs of peach and grape chromosomes." width="100%"></td><td width="50%"><img src="gallery/whole_genome-r.webp" alt="Peach against grape, every chromosome drawn by ggjbrowse. Short diagonal runs scatter over most pairs of peach and grape chromosomes." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#amylase_synteny">GRCh38 over HG00133 at the amylase genes</a></b> <code>GRCh38#0#chr1:103,520,894-103,832,637</code></td></tr>
<tr><td width="50%"><img src="gallery/amylase_synteny-jbrowse.webp" alt="GRCh38 over HG00133 at the amylase genes in JBrowse. Forward blocks flank a reversed copy in the middle, with alignments of the other copies crossing over it." width="100%"></td><td width="50%"><img src="gallery/amylase_synteny-r.webp" alt="GRCh38 over HG00133 at the amylase genes drawn by ggjbrowse. Forward blocks flank a reversed copy in the middle, with alignments of the other copies crossing over it." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#amylase_zoom">3 kb at the amylase genes, the match block cut by an 80 bp deletion</a></b> <code>GRCh38#0#chr1:103,619,501-103,622,500</code></td></tr>
<tr><td width="50%"><img src="gallery/amylase_zoom-jbrowse.webp" alt="3 kb at the amylase genes, the match block cut by an 80 bp deletion in JBrowse. The deletion shows as a purple wedge narrowing to a point on HG00133's row." width="100%"></td><td width="50%"><img src="gallery/amylase_zoom-r.webp" alt="3 kb at the amylase genes, the match block cut by an 80 bp deletion drawn by ggjbrowse. The deletion shows as a purple wedge narrowing to a point on HG00133's row." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#synteny_genes">HG002's maternal chr8 over its paternal copy, each with its genes</a></b> <code>chr8_MATERNAL:5,250,001-14,250,000 chr8_PATERNAL:5,250,001-14,250,000</code></td></tr>
<tr><td width="50%"><img src="gallery/synteny_genes-jbrowse.webp" alt="HG002's maternal chr8 over its paternal copy, each with its genes in JBrowse. Forward blocks in tomato, the 4 Mb inversion crossing in blue, and the genes above and below." width="100%"></td><td width="50%"><img src="gallery/synteny_genes-r.webp" alt="HG002's maternal chr8 over its paternal copy, each with its genes drawn by ggjbrowse. Forward blocks in tomato, the 4 Mb inversion crossing in blue, and the genes above and below." width="100%"></td></tr>
<tr><td colspan="2"><b><a href="docs/gallery.md#multiway">The TP53 neighbourhood on hg38 over chimp, gorilla and orangutan</a></b> <code>chr17:7,400,001-7,700,000</code></td></tr>
<tr><td width="50%"><img src="gallery/multiway-jbrowse.webp" alt="The TP53 neighbourhood on hg38 over chimp, gorilla and orangutan in JBrowse. Each lane runs in its own genome's coordinates, every liftOver ribbon in hg38's orientation, with gaps where a genome lacks sequence the one above has." width="100%"></td><td width="50%"><img src="gallery/multiway-r.webp" alt="The TP53 neighbourhood on hg38 over chimp, gorilla and orangutan drawn by ggjbrowse. Each lane runs in its own genome's coordinates, every liftOver ribbon in hg38's orientation, with gaps where a genome lacks sequence the one above has." width="100%"></td></tr>
</table>
<!-- /gallery -->

## Quick start

```r
library(ggjbrowse)
e <- function(f) system.file("extdata", f, package = "ggjbrowse")

a <- jbrowse_alignments(e("gapdh_direct_rna.bam"), "chr12:6,534,201-6,538,700")
autoplot(a)
```

![Nanopore direct RNA reads from NA12878 across GAPDH: junction arcs joining each splice, the coverage band and the reads split at the introns](man/figures/gapdh.png)

`a` is a list of data frames, so the figure is also ordinary ggplot2:

```r
library(ggplot2)

ggplot(a) +
  geom_jbrowse_reads(aes(fill = mapq)) +
  geom_jbrowse_mismatches() +
  scale_fill_viridis_c() +
  scale_y_reverse()
```

- **Data:** every example runs on clips of public human data installed with the
  package.
- **Regions:** `"chr12:6,534,201-6,538,700"`, a contig name, a
  `chrom`/`start`/`end` data frame or a GRanges.
- **Several regions** draw end to end.
- **Whole files:** leave out the region and a reader reads every contig the file
  lists.
- **Files:** a path or a URL. CRAM needs its FASTA as `assembly`.
- **Bioconductor:** `jbrowse_features()` and `jbrowse_wiggle()` draw a GRanges
  or a data frame held in R, and `jbrowse_granges(a$reads)` gives a table back
  as one.
- **Filters:** `a$reads <- subset(a$reads, mapq >= 20)` drops their mismatches,
  gaps and clips too.
- **Colors and keys:** the geoms paint the display's colors; `guides_jbrowse(a)`
  adds its keys.
- **The display's decisions** are columns:
  `a$junctions$shown <- a$junctions$shown & a$junctions$count >= 5` hides thin
  junctions.
- **Saved results:** a result saved with `saveRDS()` draws again without its
  files.
- **The file's own fields** (GFF3 attributes, autoSql columns, VCF INFO and
  FORMAT) are columns.
- **Contig names:** `chr7` here, `7` there? Give each reader
  `assembly = jbrowse_assembly(fasta, aliases)`.

## Tutorials

Whole analyses done in R, each on the data and question of a
[JBrowse tutorial](https://jbrowse.org/jb2/docs/tutorials/):

- [Methylation (bisulfite) in R](docs/tutorials/bisulfite.md): per-read CpG, CHG
  and CHH calls, checked against MethylDackel
- [Methylation (long-read) in R](docs/tutorials/methylation.md): HG002 5mC by
  haplotype at _SNRPN_, checked against modkit
- [Differential transcript usage in R](docs/tutorials/dtu.md): satuRn on ENCODE
  muscle and liver, drawn over coverage
- [Selection scans (Drosophila DGRP) in R](docs/tutorials/population_genomics.md):
  Fst, π and Tajima's D at _Cyp6g1_ and `In(2L)t`
- [A loss-of-function allele across breeds (Dog10K) in R](docs/tutorials/dog10k_lof.md):
  the _CYP1A2_ stop codon per breed
- [RNA-seq splicing and strand in R](docs/tutorials/rnaseq.md): _ACTB_
  junctions, strand-specific coverage and IsoSeq
- [Complex rearrangements and derivative alleles (COLO829) in R](docs/tutorials/cancer_sv.md):
  the chr3, chr10 and chr12 chain
- [Mutation cohort (TCGA) in R](docs/tutorials/tcga_cohort_mutations.md):
  TCGA-BRCA _CDH1_ and _PIK3CA_ mutations by histology and subtype
- [Synteny from an all-vs-all minimap2 alignment (E. coli strains) in R](docs/tutorials/allvsall_synteny.md):
  the paa operon, the Shiga-toxin island and IAI39's inversions from one PAF

## Docs

- [Get started](vignettes/ggjbrowse.Rmd): a track, its tables, a stack,
  genotypes and synteny
- [Alignments](docs/alignments.md): BAM and CRAM (`jbrowse_alignments()`):
  color, filter, sort, split, methylation
- [Features](docs/features.md): GFF3, GTF, BED and BigBed
  (`jbrowse_features()`): gene glyphs, labels, facets
- [Wiggle](docs/wiggle.md): BigWig (`jbrowse_wiggle()`): bars, lines, density,
  rows per source, clustering
- [Variants](docs/variants.md): VCF (`jbrowse_variants()`): genotypes by sample,
  bands, clustering
- [Synteny](docs/synteny.md): PAF, PIF, delta, chain and MashMap: ribbons,
  dotplots, several genomes
- [Stacks](docs/stack.md): several tracks (`jbrowse_stack()`): end-to-end
  regions, collapsed introns
- [Grammar](docs/grammar.md): the geoms, keys, scales and facets that
  `autoplot()` composes
- [API](docs/api.md): every reader, helper and geom, what each returns, and the
  table keys
- [Gallery](docs/gallery.md): the R and `jb2export` code of each figure
- [FAQ](docs/faq.md): how the engine works, what one call does, common errors

## Not yet

- A CRAN submission: the new-submission NOTE from `R CMD check --as-cran`, and
  the 7.9 MB installed size

## See also

- [JBrowse 2](https://jbrowse.org)
- [JBrowseR](https://github.com/GMOD/JBrowseR) - JBrowse 2 as an R htmlwidget

Other R tools

- [ggbandage](https://github.com/GMOD/ggbandage) - pangenome graphs as ggplot2
  layers
- [ggtubemap](https://github.com/GMOD/ggtubemap) - pangenome tubemaps as ggplot2
  layers

## Academic use

Written with [NHGRI](https://www.genome.gov) funding as part of
[JBrowse](https://jbrowse.org); please cite its most recent paper.

## License

Apache License 2.0 © [Colin Diesh](https://github.com/cmdcolin)
