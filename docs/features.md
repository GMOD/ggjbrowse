# Feature tracks

`jbrowse_features()` reads a GFF3, GTF, BED or BigBed region through
JBrowse's feature display and returns what it draws:

- each feature on its row, its gene glyph's boxes, intron lines, strand
  chevrons and arrows in their colors, and its transcripts
- the labels the display shows at that zoom, scaled to keep to the room the
  layout left them at any output size

`display` takes the display's settings (`encoding`, `displayMode`,
`labels`, `geneGlyphMode`, `filter`, ...), and `width` is the
pixel width the display lays the region out across, which decides which
names fit. `jbrowse_stack(genes, reads)` draws genes over reads
([GENCODE genes](gallery.md#genes_and_reads)).

- Under `facet = "strand"`, or `list(field = "type", sort = ...,
  hidden = ...)`, the display packs a section per value, and `autoplot()`
  draws each section in its own panel.
- A glyph's marks take any column of `features` or `subfeatures` in `aes()`,
  a GFF3 attribute or a column you add. A transcript's mark takes its
  transcript's value, or its gene's where the transcript states none.

The example reads `e()` from the [quick start](../README.md#quick-start).

```r
library(ggplot2)

gapdh <- jbrowse_features(e("gapdh_gencode.gff3.gz"),
  "chr12:6,534,201-6,538,700")
ggplot(gapdh) +
  geom_jbrowse_glyphs(aes(fill = transcript_type)) +
  geom_jbrowse_labels() +
  scale_y_reverse()
```
