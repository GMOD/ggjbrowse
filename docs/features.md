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

## A row per sample or cell type

JBrowse's multi-row feature display draws a painting, such as chromatin
states or inheritance blocks, as a row per value of a field. ggjbrowse has no
reader for that display. The feature table holds the field and the file's
colors, so a facet draws the same rows. Here the field is ENCODE's Broad
ChromHMM `cellType`, and each state is drawn in the `itemRgb` its BigBed
gives it:

```r
locus <- c(start = 6480000, end = 6580000)
states <- jbrowse_features(
  "https://jbrowse.org/demos/chromhmm/wgEncodeBroadHmm.multirow.bb",
  "chr12:6,480,001-6,580,000")$features
hex <- vapply(strsplit(states$itemRgb, ","), function(v)
  rgb(v[1], v[2], v[3], maxColorValue = 255), "")
palette <- tapply(hex, states$name, `[`, 1)
palette <- palette[order(as.integer(sub("_.*", "", names(palette))))]

ggplot(states) +
  geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = name)) +
  scale_fill_manual("Chromatin state", values = palette,
    breaks = names(palette)) +
  facet_grid(cellType ~ ., switch = "y") +
  coord_cartesian(xlim = locus, expand = FALSE) +
  scale_x_continuous("chr12", labels = scales::comma) +
  scale_y_continuous(NULL, breaks = NULL) +
  theme_minimal() +
  theme(strip.text.y.left = element_text(angle = 0))
```

The display's row settings (`sort`, `kept`, `groups`, row colors) are not
read; order or filter the rows with a factor of `cellType`.
