# Supplementary Figure 4


### Panel A: Classical Monocyte Gene Expression UMAP

``` r
res_0.9 <- readRDS(
  here::here(
    "data", "processed", "02_internal_pbmc_scrna",
    "seurat.integrated2_monaco_umap_res0.9.rds"
  )
)

# Classical Monocytes with gene list ----
DefaultAssay(res_0.9) = 'originalexp'

# subset to classical monocytes
Idents(res_0.9) <- res_0.9$cell_type_fine
classical_monocytes <- subset(res_0.9, idents = "Classical mono")

plot_genes <- c("CD14", "FCGR3A", "HBEGF", "GPR183", "RASGEF1B", "ATF3", "IER3", "MXD1", "CCL3L1", "NR4A1", "NFIL3", "NAMPT", "SGK1", "RIPK2", "BCL2A1", "TMEM170B", "EGR1", "CXCL8", "EREG", "ZFP36", "PLAUR", "BTG2", "KLF10", "C5AR1", "IFITM3", "RGS2", "STK17B", "PF4", "PPBP")

annot <- AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db, # the database
      keys = plot_genes, # which genes to look up in the database
      keytype = "SYMBOL", # type of identifier in the previous argument 
      columns = c("ENSEMBL") # the info to get from the database
    )
annot <- annot[!annot$ENSEMBL %in% c("ENSG00000237155", "ENSG00000230128", "ENSG00000227231", "ENSG00000235030", "ENSG00000206478", "ENSG00000277796", "ENSG00000277768", "ENSG00000277336"),]

annot$SYMBOL <- gsub("FCGR3A", "CD16", annot$SYMBOL)

missing_plot_genes <- setdiff(annot$ENSEMBL, rownames(classical_monocytes))
stopifnot(length(missing_plot_genes) == 0)

all_umap_df <- res_0.9@meta.data |>
  rownames_to_column("cell") |>
  filter(!is.na(cell_type_fine), cell_type_fine != "LD basophils") |>
  dplyr::select(cell) |>
  left_join(
    Seurat::Embeddings(res_0.9, "umap") |>
      as_tibble(rownames = "cell") |>
      setNames(c("cell", "umap_1", "umap_2")),
    by = "cell"
  )

classic_mono_umap_df <- Seurat::Embeddings(classical_monocytes, "umap") |>
  as_tibble(rownames = "cell") |>
  setNames(c("cell", "umap_1", "umap_2"))

classic_mono_expression_df <- Seurat::FetchData(
  classical_monocytes,
  vars = annot$ENSEMBL
) |>
  rownames_to_column("cell") |>
  pivot_longer(
    cols = -cell,
    names_to = "ENSEMBL",
    values_to = "expression"
  ) |>
  left_join(annot, by = "ENSEMBL") |>
  left_join(classic_mono_umap_df, by = "cell") |>
  mutate(SYMBOL = factor(SYMBOL, levels = annot$SYMBOL)) |>
  group_by(SYMBOL) |>
  mutate(
    max_expression = max(expression, na.rm = TRUE),
    expression_scaled = if_else(
      max_expression > 0,
      expression / max_expression,
      0
    )
  ) |>
  ungroup() |>
  dplyr::select(-max_expression)

classic_mono_background_df <- tidyr::expand_grid(
  all_umap_df,
  SYMBOL = factor(annot$SYMBOL, levels = annot$SYMBOL)
)

s9_umap_point_size <- 0.03767612
s9_umap_point_stroke <- 0

classic_mono_umap <- ggplot() +
  geom_point(
    data = classic_mono_background_df,
    aes(x = umap_2, y = umap_1),
    size = s9_umap_point_size,
    stroke = s9_umap_point_stroke,
    shape = 19,
    color = "grey85"
  ) +
  geom_point(
    data = classic_mono_expression_df,
    aes(x = umap_2, y = umap_1, color = expression_scaled),
    size = s9_umap_point_size,
    alpha = 1,
    stroke = s9_umap_point_stroke,
    shape = 19
  ) +
  facet_wrap(~ SYMBOL, ncol = 6) +
  scale_color_gradientn(colors = c("lightgrey", "blue"), limits = c(0, 1)) +
  coord_equal() +
  ggthemes::theme_tufte(base_size = 8, base_family = "Arial") +
  xlab("UMAP 1 \u27f6") +
  ylab(expression("UMAP 2 \u27f6")) +
  umap_arial_text_min_8 +
  theme(
    legend.position = "none",
    strip.text = element_text(family = "Arial", size = 8),
    plot.margin = margin(0, 0, 0, 0, unit = "pt")
  )

figureS4a <- here::here(
  "fig_s4_files",
  "figure_S04a_classical_monocyte_gene_expression_umap.png"
)

ggsave(
  figureS4a,
  classic_mono_umap,
  height = 5,
  width = 6.1,
  units = "in",
  dpi = 300,
  device = ragg::agg_png,
  bg = "white"
)

knitr::include_graphics(figureS4a)
```

![](fig_s4_files/figure_S04a_classical_monocyte_gene_expression_umap.png)

### Panel B: Classical monocyte pseudobulk differential expression

``` r
# Pseudobulk T1-vs-T4 differential expression using the same paired samples
# and sign convention as Fig. 5E/5F: positive log2FC means higher at T1.
classical_mono_counts <- Seurat::AggregateExpression(
  classical_monocytes,
  group.by = "sample",
  slot = "counts",
  assays = "originalexp",
  return.seurat = FALSE
)$originalexp

de_samples <- c("L204127_T1", "L204127_T4", "L204185_T1", "L204185_T4")

colnames(classical_mono_counts) <- str_replace_all(
  colnames(classical_mono_counts),
  "-",
  "_"
)

classical_mono_counts <- classical_mono_counts[, de_samples]

classical_mono_coldata <- classical_monocytes@meta.data |>
  as_tibble() |>
  filter(sample %in% de_samples) |>
  distinct(sample, Subject_ID, time) |>
  mutate(
    Subject_ID = factor(Subject_ID),
    time = relevel(factor(time), ref = "T4")
  ) |>
  arrange(match(sample, de_samples)) |>
  column_to_rownames("sample")

stopifnot(identical(colnames(classical_mono_counts), rownames(classical_mono_coldata)))

classical_mono_dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = round(classical_mono_counts),
  colData = classical_mono_coldata,
  design = ~ Subject_ID + time
)

classical_mono_dds <- DESeq2::DESeq(classical_mono_dds)

classical_mono_de <- DESeq2::results(
  classical_mono_dds,
  contrast = c("time", "T1", "T4")
) |>
  as.data.frame() |>
  rownames_to_column("ENSEMBL") |>
  inner_join(annot, by = "ENSEMBL") |>
  mutate(SYMBOL = factor(SYMBOL, levels = annot$SYMBOL))

classic_mono_detected_expression_df <- classic_mono_expression_df |>
  filter(expression > 0)

classic_mono_de_overlay_df <- classic_mono_detected_expression_df |>
  inner_join(
    classical_mono_de |>
      dplyr::select(ENSEMBL, SYMBOL, log2FoldChange, padj),
    by = c("ENSEMBL", "SYMBOL")
  )

stopifnot(all(classic_mono_de_overlay_df$expression > 0))

de_limit <- max(abs(classical_mono_de$log2FoldChange), na.rm = TRUE)

classic_mono_de_umap <- ggplot() +
  geom_point(
    data = classic_mono_background_df,
    aes(x = umap_2, y = umap_1),
    size = s9_umap_point_size,
    stroke = s9_umap_point_stroke,
    shape = 19,
    color = "grey85"
  ) +
  geom_point(
    data = classic_mono_de_overlay_df,
    aes(x = umap_2, y = umap_1, color = log2FoldChange),
    size = s9_umap_point_size,
    alpha = 1,
    stroke = s9_umap_point_stroke,
    shape = 19
  ) +
  facet_wrap(~ SYMBOL, ncol = 6) +
     scale_color_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-de_limit, de_limit),
    name = expression(log[2](T1/T4)),
    guide = guide_colorbar(
      direction = "vertical",
      title.position = "left",
      label.position = "right",
      label.hjust = 1,
      barheight = grid::unit(0.55, "in"),
      barwidth = grid::unit(0.08, "in")
    )
  ) +
  coord_equal() +
  ggthemes::theme_tufte(base_size = 8, base_family = "Arial") +
  xlab("UMAP 1 \u27f6") +
  ylab(expression("UMAP 2 \u27f6")) +
  umap_arial_text_min_8 +
  theme(
    strip.text = element_text(family = "Arial", size = 8),
    legend.position = c(0.92, 0.09),
    legend.justification = c(0.5, 0.5),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.title = element_text(
      family = "Arial",
      size = 8,
      angle = 90,
      hjust = 0.5
    ),
    legend.text = element_text(
      family = "Arial",
      size = 8,
      hjust = 1,
      margin = margin(l = 1.5)
    ),
    plot.margin = margin(0, 0, 0, 0, unit = "pt")
  )

figureS4b <- here::here(
  "fig_s4_files",
  "figure_S04b_classical_monocyte_pseudobulk_fold_change_umap.png"
)

ggsave(
  figureS4b,
  classic_mono_de_umap,
  height = 5,
  width = 6.1,
  units = "in",
  dpi = 300,
  device = ragg::agg_png,
  bg = "white"
)

knitr::include_graphics(figureS4b)
```

![](fig_s4_files/figure_S04b_classical_monocyte_pseudobulk_fold_change_umap.png)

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
    [1] grid      stats     graphics  grDevices utils     datasets  methods  
    [8] base     

    other attached packages:
     [1] Seurat_5.5.1           SeuratObject_5.4.0     sp_2.2-3              
     [4] ggpubr_1.0.0           mice_3.19.0            ggraph_2.2.2          
     [7] Hmisc_5.3-0            clusterProfiler_4.18.4 ComplexHeatmap_2.26.1 
    [10] limma_3.66.0           conflicted_1.2.0       patchwork_1.3.2       
    [13] here_1.0.2             readxl_1.5.0.1         lubridate_1.9.5       
    [16] forcats_1.0.1          stringr_1.6.0          dplyr_1.2.1           
    [19] purrr_1.2.2            readr_2.2.0            tidyr_1.3.2           
    [22] tibble_3.3.1           ggplot2_4.0.3          tidyverse_2.0.0       

    loaded via a namespace (and not attached):
      [1] IRanges_2.44.0              R.methodsS3_1.8.2          
      [3] nnet_7.3-20                 goftest_1.2-3              
      [5] Biostrings_2.78.0           vctrs_0.7.3                
      [7] ggtangle_0.1.3              spatstat.random_3.5-2      
      [9] digest_0.6.39               png_0.1-9                  
     [11] shape_1.4.6.1               ggrepel_0.9.8              
     [13] deldir_2.0-4                parallelly_1.48.0          
     [15] MASS_7.3-65                 fontLiberation_0.1.0       
     [17] reshape2_1.4.5              foreach_1.5.2              
     [19] httpuv_1.6.17               BiocGenerics_0.56.0        
     [21] qvalue_2.42.0               withr_3.0.3                
     [23] xfun_0.61                   ggfun_0.2.1                
     [25] survival_3.8-3              memoise_2.0.1              
     [27] Seqinfo_1.0.0               gson_0.2.1                 
     [29] systemfonts_1.3.2           ragg_1.5.2                 
     [31] tidytree_0.4.8              zoo_1.9-1                  
     [33] GlobalOptions_0.1.4         pbapply_1.7-5              
     [35] R.oo_1.27.1                 Formula_1.2-6              
     [37] KEGGREST_1.50.0             promises_1.5.0             
     [39] otel_0.2.0                  httr_1.4.9                 
     [41] rstatix_1.1.0               globals_0.19.1             
     [43] fitdistrplus_1.2-6          rstudioapi_0.19.0          
     [45] pan_2.0                     miniUI_0.1.2               
     [47] generics_0.1.4              DOSE_4.4.0                 
     [49] base64enc_0.1-6             S4Vectors_0.48.1           
     [51] polyclip_1.10-7             SparseArray_1.10.10        
     [53] xtable_1.8-8                doParallel_1.0.17          
     [55] evaluate_1.0.5              S4Arrays_1.10.1            
     [57] hms_1.1.4                   glmnet_5.1                 
     [59] GenomicRanges_1.62.1        irlba_2.3.7                
     [61] colorspace_2.1-3            ROCR_1.0-12                
     [63] reticulate_1.47.0           spatstat.data_3.1-9        
     [65] magrittr_2.0.5              lmtest_0.9-40              
     [67] later_1.4.8                 viridis_0.6.5              
     [69] ggtree_4.0.5                lattice_0.22-7             
     [71] spatstat.geom_3.8-3         future.apply_1.20.2        
     [73] scattermore_1.2             cowplot_1.2.0              
     [75] matrixStats_1.5.0           RcppAnnoy_0.0.23           
     [77] pillar_1.11.1               nlme_3.1-168               
     [79] iterators_1.0.14            compiler_4.5.1             
     [81] RSpectra_0.16-2             stringi_1.8.9              
     [83] jomo_2.7-6                  tensor_1.5.1               
     [85] minqa_1.2.8                 SummarizedExperiment_1.40.0
     [87] plyr_1.8.9                  crayon_1.5.3               
     [89] abind_1.4-8                 gridGraphics_0.5-1         
     [91] locfit_1.5-9.12             graphlayouts_1.2.5         
     [93] org.Hs.eg.db_3.22.0         bit_4.6.0                  
     [95] fastmatch_1.1-8             codetools_0.2-20           
     [97] textshaping_1.0.5           GetoptLong_1.1.1           
     [99] plotly_4.12.1               mime_0.13                  
    [101] splines_4.5.1               circlize_0.4.18            
    [103] Rcpp_1.1.2                  fastDummies_1.7.6          
    [105] tidydr_0.0.6                cellranger_1.1.0           
    [107] knitr_1.52                  blob_1.3.0                 
    [109] clue_0.3-68                 lme4_2.0-6                 
    [111] fs_2.1.0                    listenv_1.0.0              
    [113] checkmate_2.3.4             Rdpack_2.6.6               
    [115] ggsignif_0.6.4              ggplotify_0.1.3            
    [117] Matrix_1.7-3                statmod_1.5.2              
    [119] tzdb_0.5.0                  tweenr_2.0.3               
    [121] pkgconfig_2.0.3             tools_4.5.1                
    [123] cachem_1.1.0                rbibutils_2.4.1            
    [125] RSQLite_3.53.3              viridisLite_0.4.3          
    [127] DBI_1.3.0                   fastmap_1.2.0              
    [129] rmarkdown_2.32              scales_1.4.0               
    [131] ica_1.0-3                   broom_1.0.13               
    [133] dotCall64_1.2               carData_3.0-6              
    [135] RANN_2.6.3                  rpart_4.1.24               
    [137] farver_2.1.2                reformulas_0.4.4           
    [139] tidygraph_1.3.1             scatterpie_0.2.6           
    [141] yaml_2.3.12                 MatrixGenerics_1.22.0      
    [143] foreign_0.8-90              ggthemes_6.0.0             
    [145] cli_3.6.6                   stats4_4.5.1               
    [147] lifecycle_1.0.5             uwot_0.2.5                 
    [149] Biobase_2.70.0              backports_1.5.1            
    [151] BiocParallel_1.44.0         timechange_0.4.0           
    [153] gtable_0.3.6                rjson_0.2.23               
    [155] ggridges_0.5.7              progressr_1.0.0            
    [157] parallel_4.5.1              ape_5.8-1                  
    [159] jsonlite_2.0.0              RcppHNSW_0.7.0             
    [161] mitml_0.4-5                 bit64_4.8.6                
    [163] Rtsne_0.17                  yulab.utils_0.2.5          
    [165] spatstat.utils_3.2-5        GOSemSim_2.36.0            
    [167] spatstat.univar_3.2-0       R.utils_2.13.0             
    [169] lazyeval_0.2.3              shiny_1.14.0               
    [171] htmltools_0.5.9             enrichplot_1.30.5          
    [173] GO.db_3.22.0                sctransform_0.4.3          
    [175] rappdirs_0.3.4              glue_1.8.1                 
    [177] spam_2.11-4                 XVector_0.50.0             
    [179] gdtools_0.5.1               rprojroot_2.1.1            
    [181] treeio_1.34.0               gridExtra_2.3.1            
    [183] boot_1.3-31                 igraph_2.3.4               
    [185] R6_2.6.1                    DESeq2_1.50.2              
    [187] ggiraph_0.9.6               labeling_0.4.3             
    [189] cluster_2.1.8.3             aplot_0.3.2                
    [191] nloptr_2.2.1                DelayedArray_0.36.1        
    [193] tidyselect_1.2.1            htmlTable_2.5.0            
    [195] ggforce_0.5.0               fontBitstreamVera_0.1.1    
    [197] car_3.1-5                   AnnotationDbi_1.72.0       
    [199] future_1.76.0               KernSmooth_2.23-26         
    [201] S7_0.2.2                    fontquiver_0.2.1           
    [203] data.table_1.18.6.1         htmlwidgets_1.6.4          
    [205] fgsea_1.36.2                RColorBrewer_1.1-3         
    [207] rlang_1.3.0                 spatstat.sparse_3.2-0      
    [209] spatstat.explore_3.8-3      ggnewscale_0.5.2           
