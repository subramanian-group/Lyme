# Supplementary Figure 6



``` r
# Functions ---------------------------------------------------------------

# DESeq wrapper. Matrix.utils is loaded in the libraries chunk above; package
# installation is intentionally kept outside the render workflow.
DESeq_wrapper = function(sub){
  # Subset metadata to only include the cluster and sample IDs to aggregate across
  groups <- sub@meta.data[, c("Identity", "orig.ident")]
  # Aggregate across cluster-sample groups
  pb <- Matrix.utils::aggregate.Matrix(t(sub@assays$RNA@counts),
                         groupings = groups, fun = "sum")
  splitf <- sapply(stringr::str_split(rownames(pb),
                                      pattern = "_",
                                      n = 2),`[`, 1)
  pb <- split.data.frame(pb, factor(splitf)) %>% lapply(function(u)
    set_colnames(t(u), stringr::str_extract(rownames(u), "(?<=_)[:alnum:]+")))
  get_sample_ids <- function(x){
    pb[[x]] %>%
      colnames()
  }
  de_samples <- map(1:length(unique(sub$Identity)), get_sample_ids) %>%
    unlist()
  samples_list <- map(1:length(unique(sub$Identity)), get_sample_ids)
  
  get_cluster_ids <- function(x){
    rep(names(pb)[x],
        each = length(samples_list[[x]]))
  }
  de_cluster_ids <- map(1:length(unique(sub$Identity)), get_cluster_ids) %>%
    unlist()
  gg_df <- data.frame(cluster_id = de_cluster_ids,
                      sample_id = de_samples)
  ## Turn named vector into a numeric vector of number of cells per sample
  n_cells <- table(sub$orig.ident)
  sids = names(n_cells)
  n_cells = as.numeric(n_cells)
  ## Determine how to reoder the samples (rows) of the metadata to match the order of sample names in sids vector
  m <- match(sids, sub$orig.ident)
  ## Create the sample level metadata by combining the reordered metadata with the number of cells corresponding to each sample.
  ei <- data.frame(sub@meta.data[m, ],
                   n_cells, row.names = NULL)
  gg_df <- cbind(gg_df, ei[match(gg_df$sample_id,ei$orig.ident), ])
  metadata <- gg_df %>% dplyr::select(cluster_id, sample_id, condition, id)
  metadata$cluster_id = as.factor(metadata$cluster_id)
  clusters <- levels(metadata$cluster_id)
  de_samples <- map(1:length(unique(sub$Identity)), get_sample_ids) %>%
    unlist()
  
  resList = list()
  ddsList = list()
  for(i in 1:length(clusters)){
    message(paste0(i,': DE Testing on population: ',clusters[i]))
    if(min(table(metadata$condition[metadata$cluster_id==clusters[i]]))<2){
      message(i,': DEGs not computed for ',clusters[i],'. Cluster does not have enough cells.')
      ddsList[[i]] = NULL
      resList[[i]] = NULL
    }else if(length(table(metadata$condition[metadata$cluster_id==clusters[i]]))!=2){
      message(i,': DEGs not computed for ',clusters[i],'. Cluster only exists for one group.')
      ddsList[[i]] = NULL
      resList[[i]] = NULL
    }else{
      # Subset the metadata
      cluster_metadata <- metadata[which(metadata$cluster_id == clusters[i]), ]
      cluster_metadata$condition = factor(cluster_metadata$condition,levels=c('Unaffected Skin','EM Lesion'))
      # Assign the rownames of the metadata to be the sample IDs
      rownames(cluster_metadata) <- cluster_metadata$sample_id
      # Subset the counts
      counts <- pb[[clusters[i]]]
      cluster_counts <- data.frame(counts[, which(colnames(counts) %in% rownames(cluster_metadata))])
      dds <- DESeqDataSetFromMatrix(cluster_counts,
                                    colData = cluster_metadata,
                                    design = ~ id + condition) ##NOTE the id + condition this is the big change
      message('conducting degs for cluster ',clusters[i])
      dds <- DESeq(dds,quiet = T)
      ddsList[[i]] = dds
      # resultsNames(dds) # lists the coefficients
      resList[[i]] <- results(dds, name="condition_EM.Lesion_vs_Unaffected.Skin")
    }
  }
  names(resList) = clusters
  names(ddsList) = clusters
  return(list(res = resList,dds=ddsList))
}
```

``` r
# SubPopulations ------------------------------------------------------------------

load(here::here("data", "intermediate", "03_public_skin_rna", "ncells.RData"))
files = list.files(
  here::here("data", "intermediate", "03_public_skin_rna"),
  full.names = TRUE,
  pattern = "^Labeled.*\\.RData$"
)
pops = gsub(".*led_(.*)\\.RD.*","\\1",files)

resList = list()
daList = list()
```

### Panel A: Skin scRNA-seq Broad Cluster UMAP

``` r
# Top Clusters ------------------------------------------------------------

load(here::here("data", "intermediate", "03_public_skin_rna", "ncells.RData"))

# Differential Expression
load(here::here("data", "processed", "03_public_skin_rna", "combined3.RData"))
labs = labels$Manual
names(labs) = labels$cluster
combined <- RenameIdents(combined, labs)
combined$Identity = Idents(combined)
# DefaultAssay(combined) = 'RNA'
# res = DESeq_wrapper(combined)

#Sub-population Summary Plots
DefaultAssay(combined) = 'integrated'

dir.create(here::here("fig_s6_files"), showWarnings = FALSE, recursive = TRUE)

population_levels <- c(
  "B Cell", "DC", "Endothelial", "Fibroblast", "Keratinocyte",
  "Melanocyte", "Monocyte", "Myocyte", "Neuronal", "NK Cells",
  "T Cell", "Unknown"
)

population_cols <- c(
  "B Cell" = "#c77cff",
  "DC" = "#00b6eb",
  "Endothelial" = "#00ba38",
  "Fibroblast" = "#7CAE00",
  "Keratinocyte" = "#B79F00",
  "Melanocyte" = "#619CFF",
  "Monocyte" = "#F8766D",
  "Myocyte" = "#00BFC4",
  "Neuronal" = "#C77CFF",
  "NK Cells" = "#00A087",
  "T Cell" = "#F8766D",
  "Unknown" = "#E76BF3"
)

combined$Identity <- factor(as.character(combined$Identity), levels = population_levels)
Idents(combined) <- combined$Identity

umap_label_df <- Seurat::Embeddings(combined, "umap") |>
  as.data.frame() |>
  setNames(c("UMAP_1", "UMAP_2")) |>
  tibble::rownames_to_column("cell") |>
  mutate(Identity = combined$Identity[cell]) |>
  filter(!is.na(Identity)) |>
  group_by(Identity) |>
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2),
    .groups = "drop"
  )

dim_plot <- DimPlot(
  combined,
  group.by = "Identity",
  label = FALSE,
  cols = population_cols,
  pt.size = 0.01,
  raster = FALSE
) +
  geom_text(
    data = umap_label_df,
    aes(UMAP_1, UMAP_2, label = Identity),
    inherit.aes = FALSE,
    color = "black",
    size = 3.1
  ) +
  NoLegend() +
  theme_minimal(base_size = 8) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_blank(),
    plot.margin = margin(2, 2, 2, 2)
  )

figureS6a <- here::here(
  "fig_s6_files",
  "figure_S06a_skin_scrnaseq_broad_cluster_umap.png"
)

ggsave(
  figureS6a,
  dim_plot,
  device = ragg::agg_png,
  width = 5.5,
  height = 4.1,
  units = "in",
  dpi = 300
)

knitr::include_graphics(figureS6a)
```

![](fig_s6_files/figure_S06a_skin_scrnaseq_broad_cluster_umap.png)

### Panel B: Skin scRNA-seq Broad Cluster Marker Dot Plot

``` r
dotplot_population_levels <- population_levels
combined_s6b <- subset(combined, idents = dotplot_population_levels)
combined_s6b$Identity <- factor(
  as.character(combined_s6b$Identity),
  levels = dotplot_population_levels
)

markers_small <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 2, with_ties = FALSE) %>%
  ungroup()

marker_cluster_order <- tibble(cluster = names(markers_broad)) %>%
  mutate(
    Identity = labels$Manual[match(cluster, as.character(labels$cluster))],
    Identity = factor(Identity, levels = dotplot_population_levels),
    cluster_order = as.numeric(cluster)
  ) %>%
  filter(!is.na(Identity)) %>%
  arrange(Identity, cluster_order)

marker_lookup <- split(markers_small$gene, markers_small$cluster)

feat <- lapply(marker_cluster_order$cluster, function(cluster_id) {
  top_genes <- marker_lookup[[cluster_id]]
  if (is.null(top_genes)) top_genes <- character()
  unique(c(markers_broad[[cluster_id]], top_genes))
}) %>%
  unlist() %>%
  as.character()

feat <- unique(feat[!is.na(feat) & nzchar(feat) & feat != "NA"])
feat <- feat[feat %in% rownames(combined_s6b[[DefaultAssay(combined_s6b)]])]

dp <- DotPlot(
  combined_s6b,
  features = rev(feat),
  group.by = "Identity",
  dot.scale = 5.2
) +
  coord_flip() +
  scale_y_discrete(limits = dotplot_population_levels, position = "right") +
  scale_color_gradient(
    low = "#d9d2e9",
    high = "blue",
    name = "Average Expression",
    limits = c(-1, 2),
    breaks = c(-1, 0, 1, 2),
    oob = scales::squish
  ) +
  scale_size(
    range = c(0, 5.2),
    name = "Percent Expressed",
    limits = c(0, 100),
    breaks = c(25, 50, 75)
  ) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 8) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.25),
    axis.text.x.top = element_text(
      colour = "grey45",
      angle = 55,
      hjust = 0,
      vjust = 0,
      size = 6,
      face = "bold"
    ),
    axis.text.x.bottom = element_text(
      colour = "grey45",
      angle = 55,
      hjust = 0,
      vjust = 0.5,
      size = 8,
      face = "bold"
    ),
    axis.text.y = element_text(colour = "grey45", size = 4.5, face = "bold"),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2, 2, 2, 2)
  ) +
  guides(
    size = guide_legend(
      title.position = "top",
      order = 1,
      override.aes = list(color = "black")
    ),
    color = guide_colorbar(
      title.position = "top",
      order = 2,
      barwidth = unit(26, "mm"),
      barheight = unit(3, "mm")
    )
  )

figureS6b <- here::here(
  "fig_s6_files",
  "figure_S06b_skin_scrnaseq_broad_cluster_marker_dotplot.png"
)

ggsave(
  figureS6b,
  dp,
  device = ragg::agg_png,
  width = 5.25,
  height = 6.25,
  units = "in",
  dpi = 300
)

knitr::include_graphics(figureS6b)
```

![](fig_s6_files/figure_S06b_skin_scrnaseq_broad_cluster_marker_dotplot.png)

``` r
# Subpopulation differential abundance
meta = combined@meta.data %>% group_by(orig.ident,Identity) %>% mutate(count = n())
meta = meta %>% group_by(orig.ident) %>% mutate(total_cells_sub = n())
meta_sub = meta[!duplicated(paste0(meta$orig.ident,meta$Identity)),c('orig.ident','id','Identity','condition','count','total_cells_sub')]
meta_sub$total_cells_all = n_cells$total_cells[match(meta_sub$orig.ident,n_cells$orig.ident)]
meta_sub$pop = meta_sub$count/meta_sub$total_cells_sub
meta_sub$pot = meta_sub$count/meta_sub$total_cells_all
meta_split = split(meta_sub,meta_sub$Identity)
wilcox_parent = list()
wilcox_total = list()
for(j in 1:length(meta_split)){
  ids = names(table(meta_split[[j]]$id)==2)[table(meta_split[[j]]$id)==2]
  meta_split[[j]] = meta_split[[j]][meta_split[[j]]$id%in%ids,]
  meta_split[[j]] = meta_split[[j]][order(meta_split[[j]]$id),]
  if(nrow(meta_split[[j]])>1){
    meta_split_split = split(meta_split[[j]],meta_split[[j]]$condition)
    x = meta_split_split$`EM Lesion`$pop
    y = meta_split_split$`Unaffected Skin`$pop
    wilcox_parent[[j]] = data.frame(p = wilcox.test(x,y,
                                                    alternative = 'two.sided',
                                                    paired = T)$p.value,
                                    `Fold Change` = mean(x/y))
    x = meta_split_split$`EM Lesion`$pot
    y = meta_split_split$`Unaffected Skin`$pot
    wilcox_total[[j]] = data.frame(p = wilcox.test(x,y,
                                                   alternative = 'two.sided',
                                                   paired = T)$p.value,
                                   `Fold Change` = mean(x/y))
  }else{
    wilcox_parent[[j]] = NA
    wilcox_total[[j]] = NA
  }
}
names(wilcox_parent) = names(meta_split)
names(wilcox_total) = names(meta_split)
meta_sub = do.call(rbind,meta_split)
da = list(parent = wilcox_parent, total = wilcox_total, plotting_data = meta_sub)

dp
```

![](fig_s6_files/figure-commonmark/figureS6b_broad_cluster_markers-2.png)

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
    [1] grid      stats4    stats     graphics  grDevices utils     datasets 
    [8] methods   base     

    other attached packages:
     [1] conflicted_1.2.0            datapasta_3.1.0            
     [3] here_1.0.2                  scCATCH_3.2.2              
     [5] Seurat_5.5.1                SeuratObject_5.4.0         
     [7] sp_2.2-3                    Matrix.utils_0.9.8         
     [9] Matrix_1.7-3                metap_1.14                 
    [11] multtest_2.66.0             factoextra_2.2.0           
    [13] UpSetR_1.4.1                VennDiagram_1.8.2          
    [15] futile.logger_1.4.9         pheatmap_1.0.13            
    [17] ComplexHeatmap_2.26.1       GEOquery_2.78.0            
    [19] DESeq2_1.50.2               SummarizedExperiment_1.40.0
    [21] Biobase_2.70.0              MatrixGenerics_1.22.0      
    [23] matrixStats_1.5.0           GenomicRanges_1.62.1       
    [25] Seqinfo_1.0.0               IRanges_2.44.0             
    [27] S4Vectors_0.48.1            BiocGenerics_0.56.0        
    [29] generics_0.1.4              ggplotify_0.1.3            
    [31] ggpubr_1.0.0                Hmisc_5.3-0                
    [33] RColorBrewer_1.1-3          camcorder_0.1.0            
    [35] cowplot_1.2.0               patchwork_1.3.2            
    [37] geomtextpath_0.2.0          ggnewscale_0.5.2           
    [39] gghighlight_0.5.0           ggstance_0.3.7             
    [41] ggrepel_0.9.8               lubridate_1.9.5            
    [43] forcats_1.0.1               stringr_1.6.0              
    [45] dplyr_1.2.1                 purrr_1.2.2                
    [47] readr_2.2.0                 tidyr_1.3.2                
    [49] tibble_3.3.1                ggplot2_4.0.3              
    [51] tidyverse_2.0.0            

    loaded via a namespace (and not attached):
      [1] spatstat.sparse_3.2-0  fs_2.1.0               httr_1.4.9            
      [4] doParallel_1.0.17      numDeriv_2016.8-1.1    sctransform_0.4.3     
      [7] tools_4.5.1            backports_1.5.1        R6_2.6.1              
     [10] uwot_0.2.5             sn_2.1.3               GetoptLong_1.1.1      
     [13] withr_3.0.3            prettyunits_1.2.0      gridExtra_2.3.1       
     [16] progressr_1.0.0        cli_3.6.6              textshaping_1.0.5     
     [19] pacman_0.5.1           formatR_1.14           spatstat.explore_3.8-3
     [22] fastDummies_1.7.6      sandwich_3.1-3         labeling_0.4.3        
     [25] spatstat.data_3.1-9    mvtnorm_1.4-2          S7_0.2.2              
     [28] ggridges_0.5.7         pbapply_1.7-5          systemfonts_1.3.2     
     [31] yulab.utils_0.2.5      foreign_0.8-90         svglite_2.2.2         
     [34] rentrez_1.2.4          parallelly_1.48.0      plotrix_3.8-14        
     [37] limma_3.66.0           rstudioapi_0.19.0      gridGraphics_0.5-1    
     [40] shape_1.4.6.1          spatstat.random_3.5-2  ica_1.0-3             
     [43] car_3.1-5              abind_1.4-8            lifecycle_1.0.5       
     [46] multcomp_1.4-32        yaml_2.3.12            carData_3.0-6         
     [49] mathjaxr_2.0-0         SparseArray_1.10.10    Rtsne_0.17            
     [52] promises_1.5.0         crayon_1.5.3           miniUI_0.1.2          
     [55] lattice_0.22-7         magick_2.9.1           pillar_1.11.1         
     [58] knitr_1.52             rjson_0.2.23           future.apply_1.20.2   
     [61] codetools_0.2-20       mutoss_0.1-14          glue_1.8.1            
     [64] spatstat.univar_3.2-0  data.table_1.18.6.1    gifski_1.32.0-2       
     [67] vctrs_0.7.3            png_0.1-9              spam_2.11-4           
     [70] Rdpack_2.6.6           gtable_0.3.6           cachem_1.1.0          
     [73] xfun_0.61              rbibutils_2.4.1        S4Arrays_1.10.1       
     [76] mime_0.13              survival_3.8-3         iterators_1.0.14      
     [79] statmod_1.5.2          fitdistrplus_1.2-6     TH.data_1.1-5         
     [82] ROCR_1.0-12            nlme_3.1-168           progress_1.2.3        
     [85] RcppAnnoy_0.0.23       rprojroot_2.1.1        irlba_2.3.7           
     [88] KernSmooth_2.23-26     otel_0.2.0             rpart_4.1.24          
     [91] colorspace_2.1-3       nnet_7.3-20            mnormt_2.1.2          
     [94] tidyselect_1.2.1       compiler_4.5.1         htmlTable_2.5.0       
     [97] xml2_1.6.0             TFisher_0.2.1          DelayedArray_0.36.1   
    [100] plotly_4.12.1          checkmate_2.3.4        scales_1.4.0          
    [103] lmtest_0.9-40          rappdirs_0.3.4         goftest_1.2-3         
    [106] digest_0.6.39          spatstat.utils_3.2-5   rmarkdown_2.32        
    [109] XVector_0.50.0         htmltools_0.5.9        pkgconfig_2.0.3       
    [112] base64enc_0.1-6        fastmap_1.2.0          rlang_1.3.0           
    [115] GlobalOptions_0.1.4    htmlwidgets_1.6.4      shiny_1.14.0          
    [118] farver_2.1.2           zoo_1.9-1              jsonlite_2.0.0        
    [121] BiocParallel_1.44.0    magrittr_2.0.5         Formula_1.2-6         
    [124] dotCall64_1.2          Rcpp_1.1.2             reticulate_1.47.0     
    [127] stringi_1.8.9          MASS_7.3-65            plyr_1.8.9            
    [130] parallel_4.5.1         listenv_1.0.0          deldir_2.0-4          
    [133] splines_4.5.1          tensor_1.5.1           hms_1.1.4             
    [136] circlize_0.4.18        locfit_1.5-9.12        qqconf_1.3.2          
    [139] igraph_2.3.4           spatstat.geom_3.8-3    ggsignif_0.6.4        
    [142] RcppHNSW_0.7.0         reshape2_1.4.5         futile.options_1.0.1  
    [145] XML_3.99-0.25          evaluate_1.0.5         lambda.r_1.2.4        
    [148] tzdb_0.5.0             foreach_1.5.2          httpuv_1.6.17         
    [151] polyclip_1.10-7        grr_0.9.5              RANN_2.6.3            
    [154] scattermore_1.2        future_1.76.0          clue_0.3-68           
    [157] broom_1.0.13           xtable_1.8-8           rsvg_2.7.0            
    [160] RSpectra_0.16-2        rstatix_1.1.0          later_1.4.8           
    [163] ragg_1.5.2             viridisLite_0.4.3      memoise_2.0.1         
    [166] cluster_2.1.8.3        timechange_0.4.0       globals_0.19.1        

