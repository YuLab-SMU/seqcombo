# seqcombo 1.37.1

+ rebuild the plotting stack on **ggtangle**: `as_seqcombo_graph()` and `virus_metrics()` create the igraph and the glyph geometry, `geom_virus()` draws every capsule, band and label as one ggplot2 layer, and `geom_reassortment_edge()` draws the flows; the low-level link geoms are `geom_virus_edge()`, `geom_virus_curve()` and `geom_virus_path()`, and the package requires R >= 4.1.0 and ggtangle (>= 0.1.7) (2026-12-03, Thu)
+ add `seqcombo()`, a one-call constructor for a long virus-segment table or a wide genotype table, and `build_virus_info_from_wide()` (2026-12-04, Fri)
+ draw viruses as round glyphs in panel units through the coordinate transform, so `coord_flip()`, reversed and log scales work, and trim links to the capsule while the panel is drawn for every link style (2026-12-16, Wed)
+ draw labels after the links with a light halo, and move a label when its position would leave the panel, cover another virus or overlap another label (`label_avoid = FALSE` keeps `label_position` fixed) (2026-12-17, Thu)
+ spread viruses that share a sampling coordinate by their own size in `layout_timeline()`, accept any ggtangle/igraph layout name in `set_layout()`, and give isolated viruses coordinates (2026-12-16, Wed)
+ draw the segment-origin key as a regular ggplot2 guide from the same scale as the bands, in an empty corner of the panel when there is one (2026-12-16, Wed)
+ support `aes()` alongside `~variable`, `parse = TRUE`/`"emoji"` labels and mapped link aesthetics, and draw a flow only in the facet panel that contains both endpoints (2026-12-03, Thu)
+ use `label_size`/`label_colour` for virus labels (`t_size`/`t_color` still work with a warning), accept both colour spellings, and make `theme_seqcombo()` (renamed from `theme_seqcombo_pub()`) the default theme (2026-12-17, Thu)
+ add the curated host palette (`seqcombo_host_palette()`, `apply_seqcombo_palette()`, `scale_seqcombo_host()`) (2026-08-27, Thu)
+ add `seqcombo_data` helpers, `autoplot()`, `print()`/`summary()` methods, `plot_flow_reports()` for group or unresolved conclusions and the `long`/`genotype` teaching data; reject invalid segment colours early (2026-12-16, Wed)

# seqcombo 1.36.0

+ Bioconductor RELEASE_3_24 (2026-11-25, Wed)

# seqcombo 1.34.0

+ Bioconductor RELEASE_3_23 (2026-04-29, Wed)

# seqcombo 1.32.0

+ Bioconductor RELEASE_3_22 (2025-11-01, Sat)

# seqcombo 1.30.0

+ Bioconductor RELEASE_3_21 (2025-04-17, Thu)

# seqcombo 1.28.0

+ Bioconductor RELEASE_3_20 (2024-10-30, Wed)

# seqcombo 1.26.0

+ Bioconductor RELEASE_3_19 (2024-05-15, Wed)

# seqcombo 1.24.0

+ Bioconductor RELEASE_3_18 (2023-10-25, Wed)

# seqcombo 1.18.0

+ Bioconductor RELEASE_3_16 (2022-11-02, Wed)

# seqcombo 1.17.1

+ update docs (2021-12-15, Wed)
+ remove code that was incorporated into ggmsa

# seqcombo 1.16.0

+ Bioconductor RELEASE_3_14

# seqcombo 1.15.1

+ import yulab.utils (2021-08-20, Fri)
+ move `seqdiff` and `simplot` to the ggmsa package

# seqcombo 1.14.0

+ Bioconductor RELEASE_3_13

# seqcombo 1.12.0

+ Bioconductor RELEASE_3_12 (2020-10-28, Wed)

# seqcombo 1.5.1

+ fix R CMD check by importing `dplyr::n` (2019-01-02, Wed)

# seqcombo 1.1.1

+ better simplot implementation (2018-01-09, Fri)

# seqcombo 0.99.11

+ add `geom_genotype` (2017-08-29, Tue)

# seqcombo 0.99.10

+ add `geom_hybrid` (2017-08-17, Thu)

# seqcombo 0.99.9

+ add `hybrid_plot` (2017-06-30, Fri)

# seqcombo 0.0.3

+ add more parameters for plot, `by`, `xlab`, `color`, and `fill`

# seqcombo 0.0.2

+ add vignette

# seqcombo 0.0.1

+ initial version with a plot method for nucleotide differences between two aligned sequences (2016-11-16, Wed)
