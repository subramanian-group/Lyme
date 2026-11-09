# Supplementary Figure 8



### Panel A: Endothelial Subclusters

``` r
figure_s15a_dotplot <- here::here(
  "fig_s8_files",
  "figure_S08a_endothelial_subcluster_markers_dotplot.png"
)

figure_s15a_umap <- here::here(
  "fig_s8_files",
  "figure_S08a_endothelial_subclusters_umap.png"
)

figure_s15a_data <- load_subcluster_plot_data("endothelial")
figure_s15a_dotplot_plot <- plot_subcluster_dotplot(figure_s15a_data, top_label_size = 5)
figure_s15a_umap_plot <- plot_subcluster_umap(figure_s15a_data, "Endothelial cells")

ggplot2::ggsave(
  figure_s15a_dotplot,
  figure_s15a_dotplot_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

ggplot2::ggsave(
  figure_s15a_umap,
  figure_s15a_umap_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

knitr::include_graphics(c(figure_s15a_dotplot, figure_s15a_umap))
```

![Supplementary Figure
8A](fig_s8_files/figure_S08a_endothelial_subcluster_markers_dotplot.png)

![Supplementary Figure
8A](fig_s8_files/figure_S08a_endothelial_subclusters_umap.png)

### Panel B: Fibroblast Subclusters

``` r
figure_s15b_dotplot <- here::here(
  "fig_s8_files",
  "figure_S08b_fibroblast_subcluster_markers_dotplot.png"
)

figure_s15b_umap <- here::here(
  "fig_s8_files",
  "figure_S08b_fibroblast_subclusters_umap.png"
)

figure_s15b_data <- load_subcluster_plot_data("fibroblast")
figure_s15b_dotplot_plot <- plot_subcluster_dotplot(figure_s15b_data)
figure_s15b_umap_plot <- plot_subcluster_umap(figure_s15b_data, "Fibroblasts")

ggplot2::ggsave(
  figure_s15b_dotplot,
  figure_s15b_dotplot_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

ggplot2::ggsave(
  figure_s15b_umap,
  figure_s15b_umap_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

knitr::include_graphics(c(figure_s15b_dotplot, figure_s15b_umap))
```

![Supplementary Figure
8B](fig_s8_files/figure_S08b_fibroblast_subcluster_markers_dotplot.png)

![Supplementary Figure
8B](fig_s8_files/figure_S08b_fibroblast_subclusters_umap.png)

### Panel C: Keratinocyte Subclusters

``` r
figure_s15c_dotplot <- here::here(
  "fig_s8_files",
  "figure_S08c_keratinocyte_subcluster_markers_dotplot.png"
)

figure_s15c_umap <- here::here(
  "fig_s8_files",
  "figure_S08c_keratinocyte_subclusters_umap.png"
)

figure_s15c_data <- load_subcluster_plot_data("keratinocyte")
figure_s15c_dotplot_plot <- plot_subcluster_dotplot(figure_s15c_data, top_label_size = 5)
figure_s15c_umap_plot <- plot_subcluster_umap(figure_s15c_data, "Keratinocytes")

ggplot2::ggsave(
  figure_s15c_dotplot,
  figure_s15c_dotplot_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

ggplot2::ggsave(
  figure_s15c_umap,
  figure_s15c_umap_plot,
  device = ragg::agg_png,
  width = 3.5,
  height = 3.5,
  units = "in",
  dpi = 300
)

knitr::include_graphics(c(figure_s15c_dotplot, figure_s15c_umap))
```

![Supplementary Figure
8C](fig_s8_files/figure_S08c_keratinocyte_subcluster_markers_dotplot.png)

![Supplementary Figure
8C](fig_s8_files/figure_S08c_keratinocyte_subclusters_umap.png)

``` r
sessionInfo()
```

    R version 4.5.1 (2025-06-13 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26100)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] C
    system code page: 65001

    time zone: America/Los_Angeles
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    other attached packages:
     [1] conflicted_1.2.0   Seurat_5.5.1       SeuratObject_5.4.0 sp_2.2-3          
     [5] here_1.0.2         ragg_1.5.2         ggrepel_0.9.8      lubridate_1.9.5   
     [9] forcats_1.0.1      stringr_1.6.0      dplyr_1.2.1        purrr_1.2.2       
    [13] readr_2.2.0        tidyr_1.3.2        tibble_3.3.1       ggplot2_4.0.3     
    [17] tidyverse_2.0.0   

    loaded via a namespace (and not attached):
      [1] deldir_2.0-4           pbapply_1.7-5          gridExtra_2.3.1       
      [4] rlang_1.3.0            magrittr_2.0.5         RcppAnnoy_0.0.23      
      [7] otel_0.2.0             spatstat.geom_3.8-3    matrixStats_1.5.0     
     [10] ggridges_0.5.7         compiler_4.5.1         reshape2_1.4.5        
     [13] png_0.1-9              systemfonts_1.3.2      vctrs_0.7.3           
     [16] pkgconfig_2.0.3        fastmap_1.2.0          labeling_0.4.3        
     [19] promises_1.5.0         rmarkdown_2.32         tzdb_0.5.0            
     [22] xfun_0.61              cachem_1.1.0           jsonlite_2.0.0        
     [25] goftest_1.2-3          later_1.4.8            spatstat.utils_3.2-5  
     [28] irlba_2.3.7            parallel_4.5.1         cluster_2.1.8.3       
     [31] R6_2.6.1               ica_1.0-3              spatstat.data_3.1-9   
     [34] stringi_1.8.9          RColorBrewer_1.1-3     reticulate_1.47.0     
     [37] spatstat.univar_3.2-0  parallelly_1.48.0      lmtest_0.9-40         
     [40] scattermore_1.2        Rcpp_1.1.2             knitr_1.52            
     [43] tensor_1.5.1           future.apply_1.20.2    zoo_1.9-1             
     [46] pacman_0.5.1           sctransform_0.4.3      httpuv_1.6.17         
     [49] Matrix_1.7-3           splines_4.5.1          igraph_2.3.4          
     [52] timechange_0.4.0       tidyselect_1.2.1       abind_1.4-8           
     [55] yaml_2.3.12            spatstat.random_3.5-2  spatstat.explore_3.8-3
     [58] codetools_0.2-20       miniUI_0.1.2           listenv_1.0.0         
     [61] plyr_1.8.9             lattice_0.22-7         shiny_1.14.0          
     [64] withr_3.0.3            S7_0.2.2               ROCR_1.0-12           
     [67] evaluate_1.0.5         Rtsne_0.17             future_1.76.0         
     [70] fastDummies_1.7.6      survival_3.8-3         polyclip_1.10-7       
     [73] fitdistrplus_1.2-6     pillar_1.11.1          KernSmooth_2.23-26    
     [76] plotly_4.12.1          generics_0.1.4         rprojroot_2.1.1       
     [79] RcppHNSW_0.7.0         hms_1.1.4              scales_1.4.0          
     [82] globals_0.19.1         xtable_1.8-8           glue_1.8.1            
     [85] tools_4.5.1            data.table_1.18.6.1    RSpectra_0.16-2       
     [88] RANN_2.6.3             dotCall64_1.2          cowplot_1.2.0         
     [91] grid_4.5.1             nlme_3.1-168           patchwork_1.3.2       
     [94] cli_3.6.6              spatstat.sparse_3.2-0  textshaping_1.0.5     
     [97] spam_2.11-4            viridisLite_0.4.3      uwot_0.2.5            
    [100] gtable_0.3.6           digest_0.6.39          progressr_1.0.0       
    [103] htmlwidgets_1.6.4      farver_2.1.2           memoise_2.0.1         
    [106] htmltools_0.5.9        lifecycle_1.0.5        httr_1.4.9            
    [109] mime_0.13              MASS_7.3-65           

