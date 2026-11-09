# Supplementary Figure 3



### Panel A: Flow Cytometry Pipeline Schematic

``` r
source(here::here("scripts", "flow", "plot_workflow.R"))

figureS3a <- here::here(
  "fig_s3_files",
  "figure_S03a_flow_cytometry_pipeline_schematic.png"
)
dir.create(dirname(figureS3a), recursive = TRUE, showWarnings = FALSE)
ragg::agg_png(figureS3a, width = 8.5, height = 11, units = "in", res = 300,
              background = "white")
plot_flow_workflow()
invisible(dev.off())

grDevices::cairo_pdf(sub("\\.png$", ".pdf", figureS3a), width = 8.5, height = 11,
                    family = "Arial")
plot_flow_workflow()
invisible(dev.off())

knitr::include_graphics(figureS3a)
```

![Supplementary Figure 3a. Flow cytometry workflow, including the
confirmed monocyte parent
gate.](fig_s3_files/figure_S03a_flow_cytometry_pipeline_schematic.png)

### Panel B: Representative Upstream and Parent Gating

Clifford Rostomily supplied this revised representative figure on
November 4, 2026, following Naeha’s November 3 layout instructions. The
sequence shows debris exclusion, singlet discrimination, live-cell
selection, and parent gates for the T-cell, B-cell, DC/NK and monocyte
panels. Following live-cell selection, monocytes were gated as CD3−CD19−
(Dump−), followed by HLA-DR+ and CD14+ or CD16+. The Dump markers are
supported by the original gating script and monocyte-panel antibody
record. The complete three-row montage occupies Supplementary Figure 3b,
without internal A–L labels or duplicated text-only workflow blocks.
Doublet removal used 3 SD; Cliff confirmed that the illustrated 27.6%
debris retention was typical.

``` r
knitr::include_graphics(here::here(
  "fig_s3_files", "figure_S03b_representative_upstream_gating.png"
))
```

![Supplementary Figure 3b. Representative preprocessing and manually
reviewed parent
gates.](fig_s3_files/figure_S03b_representative_upstream_gating.png)

[Original PDF of panel
b](fig_s3_files/figure_S03b_representative_upstream_gating.pdf). The
event-level flow data and original preprocessing workflow remain in
`Flow_Data_and_Preprocessing.zip` at the companion Zenodo data record.

``` r
sessionInfo()
```

    R version 4.5.1 (2025-06-13 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26100)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=C                        LC_CTYPE=English_United States.utf8
    [3] LC_MONETARY=C                       LC_NUMERIC=C                       
    [5] LC_TIME=C                          

    time zone: America/Los_Angeles
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    loaded via a namespace (and not attached):
     [1] digest_0.6.39     fastmap_1.2.0     xfun_0.61         knitr_1.52       
     [5] htmltools_0.5.9   png_0.1-9         rmarkdown_2.32    lifecycle_1.0.5  
     [9] cli_3.6.6         grid_4.5.1        textshaping_1.0.5 systemfonts_1.3.2
    [13] compiler_4.5.1    rprojroot_2.1.1   here_1.0.2        tools_4.5.1      
    [17] ragg_1.5.2        evaluate_1.0.5    yaml_2.3.12       otel_0.2.0       
    [21] rlang_1.3.0       jsonlite_2.0.0   

