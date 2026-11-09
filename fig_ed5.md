# Extended Data Figure 5




### Panel A: Symptom Plot

``` r
load(here::here("data", "raw", "01_proteomics_metabolomics", "OlinkPreprocessed.RData"))

## ---------------------------
## 1. Subset samples
## ---------------------------
sams <- data$sampleData$time %in% c("T1","T3","T4") &
        data$sampleData$days_of_prior_antibiotics == 0 &
        data$sampleData$Condition == "Patient"

direct <- data$directSymptoms[sams, , drop = FALSE]
time <- data$sampleData[sams, "time"]

## ---------------------------
## 2. Clean symptom matrix
## ---------------------------
d <- direct
colnames(d)[grep("Difficult", colnames(d))] <- "Difficulty Concentrating"
colnames(d) <- gsub("\\.", " ", colnames(d))

d <- d / 7.6
d <- d[order(time), , drop = FALSE]
time <- sort(time)

rn <- rownames(d)

d <- split(as.data.frame(d), time)
d <- lapply(d, function(x) {
  x$`Avg. Symptom Score` <- rowMeans(x, na.rm = TRUE)
  x
})

d2 <- as.data.frame(do.call(rbind, d))
rownames(d2) <- rn
d2[is.na(d2)] <- 0

## ---------------------------
## 3. Ordering (rows / cols)
## ---------------------------
hc1 <- rownames(d2)[time == "T1"][hclust(dist(d2[time == "T1", ]))$order]

hc3 <- na.omit(
  rownames(d2)[time == "T3"][
    match(gsub(" T.*","", hc1),
          gsub(" T.*","", rownames(d2)[time == "T3"]))
  ]
)

hc4 <- na.omit(
  rownames(d2)[time == "T4"][
    match(gsub(" T.*","", hc1),
          gsub(" T.*","", rownames(d2)[time == "T4"]))
  ]
)

hc1 <- c(hc1, hc3, hc4)

symptom_levels <- c(
  "Fatigue",
  "Joint Pain",
  "Stiff Neck",
  "Headache",
  "Muscle Pains",
  "Loss of Appetite",
  "Difficulty Concentrating",
  "Dizziness",
  "Feverish Chilly",
  "Tingling Sensation",
  "Nausea Vomiting"
)

## ---------------------------
## 4. Long format + factors
## ---------------------------
d2_long <- data.frame(
  id = rownames(d2),
  time = c("Diagnosis","6 Months","1 Year")[match(time, unique(time))],
  dplyr::select(d2, -`Avg. Symptom Score`),
  check.names = FALSE
) %>%
  pivot_longer(cols = 3:ncol(.), values_to = "Symptom Score")

d2_long$name <- gsub("\\.([A-Z])", " \\1", d2_long$name)
d2_long$name[d2_long$name == "Tingling Abnormal Sensation"] <- "Tingling Sensation"

d2_long <- d2_long |>
  filter(name %in% symptom_levels)

d2_long$id <- factor(d2_long$id, levels = hc1, ordered = TRUE)
d2_long$name <- factor(
  d2_long$name,
  levels = rev(symptom_levels),
  ordered = TRUE
)
d2_long$time <- factor(
  d2_long$time,
  levels = c("Diagnosis","6 Months","1 Year"),
  ordered = TRUE
)

## ---------------------------
## 5. Join with sc_sampleData
## ---------------------------

sc_sampleData <- readr::read_csv(
  here::here("data", "metadata", "sc_sampleData.csv"),
  show_col_types = FALSE
)

sc_sampleData <- sc_sampleData |>
  mutate(
        sample = sample |>
          str_replace_all("^L", "") |>
          str_replace_all("_", " ") |>
          str_squish()
      ) |> 
  select(-time)

pdat <- d2_long |>
  rename(sample = id) |>
  inner_join(
    sc_sampleData,
    by = "sample"
  )

stopifnot(nrow(pdat) > 0)

## ---------------------------
## 6. Plot
## ---------------------------

symptom_plot <- pdat |> 
  ggplot(
    aes(
      x = sample,
      y = name,
      size = `Symptom Score`,
      colour = `Symptom Score`
    )
  ) +
    geom_point(alpha = 0.75) +
    scale_color_gradient(low = "white", high = "red", limits = c(0,1), breaks=seq(0, 1, by=0.25)) +
  guides(
    color = guide_legend(
      theme = theme(
        legend.title.position = "top",
        legend.title = element_text(hjust = 0.5)
      )
    ),
    size = guide_legend(
      theme = theme(
        legend.title.position = "top",
        legend.title = element_text(hjust = 0.5)
      )
    )
  ) +
    scale_size_continuous(range = c(1.5,2.5),limits = c(0,1), breaks=seq(0, 1, by=0.25))+
    facet_wrap(vars(time), nrow = 1, scales = "free_x") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
            # axis.text.x = element_blank(),
        # axis.text.y = element_text(size = 7),
      axis.title = element_blank(),
      legend.position = c(-0.55,0.92),
      # legend.position = "bottom",
      # legend.location = "plot",
      # legend.justification = "center",
      # legend.box.just = "center",
      legend.margin = margin(0, 0, 0, 0),
      legend.title = element_text(margin = margin(0, 0, 0, 0), size = 8, hjust = 0.5),
      legend.text = element_text(margin = margin(0, 0, 0, 0), size = 8),
      # legend.spacing.x = unit(0, "mm"),
      legend.key.width = unit(3, "mm"),
      legend.key.height =  unit(0, "mm"),
      # legend.key.spacing.x = unit(2, "mm"),
      legend.key.spacing.y = unit(0, "mm"),
      # legend.background = element_rect(fill = "grey85", color = NA),
      plot.margin = margin(0, 0, 0, 0))

figureED5a <- here::here(
  "fig_ed5_files",
  "figure_ED05a_pbmc_symptom_scores.png"
)

ggsave(
  figureED5a,
  symptom_plot,
  device = ragg::agg_png,
  width = 3,
  height = 3,
  units = "in",
  dpi = 600
)

knitr::include_graphics(figureED5a)
```

![](fig_ed5_files/figure_ED05a_pbmc_symptom_scores.png)

### Panel C: PBMC Small-multiples Cell-type UMAP

``` r
umap_embeddings <- Seurat::Embeddings(res_0.9, "umap") |>
  as_tibble(rownames = "cell") |>
  setNames(c("cell", "umap_1", "umap_2"))

fine_multiple_df <- res_0.9@meta.data |>
  tibble::rownames_to_column("cell") |>
  dplyr::select(cell, cell_type_fine) |>
  left_join(umap_embeddings, by = "cell") |>
  filter(!is.na(cell_type_fine), cell_type_fine != "LD basophils")

facet_levels <- setdiff(levels(fine_multiple_df$cell_type_fine), "LD basophils")

fine_multiple_background <- fine_multiple_df |>
  dplyr::select(cell, umap_1, umap_2) |>
  tidyr::crossing(
    facet_cell_type = factor(facet_levels, levels = facet_levels)
  )

fine_multiple_highlight <- fine_multiple_df |>
  mutate(facet_cell_type = factor(cell_type_fine, levels = facet_levels))

fine_multiple <- ggplot() +
  geom_point(
    data = fine_multiple_background,
    aes(x = umap_2, y = umap_1),
    size = 0.2,
    stroke = 0,
    shape = 19,
    color = "grey85"
  ) +
  geom_point(
    data = fine_multiple_highlight,
    aes(x = umap_2, y = umap_1),
    size = 0.2,
    stroke = 0,
    shape = 19,
    color = "#e14327"
  ) +
  facet_wrap(~ facet_cell_type, ncol = 7) + 
  coord_equal() +
  ggthemes::theme_tufte(base_size = 8, base_family = "Arial") + 
  xlab("UMAP 1 \u27f6") +
  ylab(expression("UMAP 2 \u27f6")) +
  umap_arial_text_min_8 +
  theme(
    legend.position = "none",
    strip.clip = "off",
    strip.text = element_text(
      family = "Arial",
      margin = margin(0, 0, 0, 0),
      size = 8
    )
  )

figureED5c <- here::here(
  "fig_ed5_files",
  "figure_ED05c_pbmc_cell_type_umap_small_multiples.png"
)

ggsave(
  figureED5c,
  fine_multiple,
  height = 5,
  width = 7.2,
  units = "in",
  dpi = 600,
  device = "png",
  bg = "white"
)

knitr::include_graphics(figureED5c)
```

![](fig_ed5_files/figure_ED05c_pbmc_cell_type_umap_small_multiples.png)

### Panel B: PBMC UMAP by Condition and Time

``` r
FigED5B_df <- res_0.9@meta.data |> 
  base::cbind(res_0.9@reductions$umap@cell.embeddings)

table(FigED5B_df$Condition, FigED5B_df$patient)
```

             
              204127 204185 205994 206002 211932 214612 218247 219519
      Control      0      0      0      0   5403   5026   6352   5789
      Patient   8511  10309     85    413      0      0      0      0

``` r
table(FigED5B_df$time, FigED5B_df$patient)
```

        
         204127 204185 205994 206002 211932 214612 218247 219519
      T1   4610   4571     85    233   5403   5026   6352   5789
      T4   3901   5738      0    180      0      0      0      0

``` r
table(FigED5B_df$time, FigED5B_df$Condition)
```

        
         Control Patient
      T1   22570    9499
      T4       0    9819

``` r
# Time and patient----

set.seed(111)

fig_ed5b_cell_type_levels <- c(
  "Classical mono",
  "Exhausted B",
  "Int mono",
  "MAIT",
  "Myeloid DCs",
  "Naive B",
  "Naive CD4 T",
  "Naive CD8 T",
  "NK cells",
  "Non-class mono",
  "Non-switch mem B",
  "Non-Vd2 gd T",
  "pDCs",
  "Plasmablasts",
  "Progenitor",
  "Switched mem B",
  "Tcm CD8 T",
  "Tem CD8 T",
  "Temra CD4 T",
  "Temra CD8 T",
  "Tfh",
  "Th1",
  "Th1/Th17",
  "Th17",
  "Th2",
  "Treg",
  "Vd2 gd T"
)

fig_ed5b_cell_type_colors <- scales::hue_pal()(length(fig_ed5b_cell_type_levels)) |>
  setNames(fig_ed5b_cell_type_levels)

fig_ed5b_cell_type_color_labels <- sprintf(
  "<span style='color:%s'>%s</span>",
  fig_ed5b_cell_type_colors,
  names(fig_ed5b_cell_type_colors)
) |>
  setNames(names(fig_ed5b_cell_type_colors))

condition_patient_time_levels <- c(
  "Control_214612_T1",
  "Patient_204127_T1",
  "Patient_204127_T4",
  "Control_211932_T1",
  "Patient_204185_T1",
  "Patient_204185_T4"
)

condition_patient_time_labels <- str_replace_all(
  condition_patient_time_levels,
  "_",
  " "
) |>
  str_replace("^(Control|Patient) ", "\\1\n")

set.seed(111)

FigED5B_df <- res_0.9@meta.data |>
  base::cbind(res_0.9@reductions$umap@cell.embeddings) |>
  filter(Condition == "Patient" | sample %in% c("L211932_T1", "L214612_T1")) |>
  unite(col = "condition_patient_time", c(Condition, Subject_ID, time), remove = FALSE) |>
  mutate(
    condition_patient_time = factor(
      condition_patient_time,
      levels = condition_patient_time_levels
    )
  ) |>
  filter(cell_type_fine %in% fig_ed5b_cell_type_levels, !is.na(condition_patient_time)) |>
  mutate(cell_type_fine = factor(cell_type_fine, levels = fig_ed5b_cell_type_levels))

fig_ed5b_target_n <- FigED5B_df |>
  count(condition_patient_time) |>
  pull(n) |>
  min()

FigED5B_df <- FigED5B_df |>
  group_by(condition_patient_time) |>
  slice_sample(n = fig_ed5b_target_n) |>
  ungroup() |>
  mutate(
    condition_patient_time = factor(
      str_replace_all(as.character(condition_patient_time), "_", " ") |>
        str_replace("^(Control|Patient) ", "\\1\n"),
      levels = condition_patient_time_labels
    )
  )

fig_ed5b <- ggplot(FigED5B_df, aes(umap_2, umap_1, color = cell_type_fine)) +
  geom_point(size = 0.3, stroke = 0, shape = 19, key_glyph = ggplot2::draw_key_blank) +
  facet_wrap(~ condition_patient_time, nrow = 2) +
  coord_equal() +
  scale_color_manual(
    values = fig_ed5b_cell_type_colors,
    breaks = fig_ed5b_cell_type_levels,
    labels = fig_ed5b_cell_type_color_labels
  ) +
  ggthemes::theme_tufte(base_size = 8, base_family = "Arial") +
  xlab("UMAP 1") +
  ylab("UMAP 2") +
  guides(
    color = guide_legend(
      title = NULL,
      ncol = 3,
      byrow = TRUE,
      keywidth = unit(0, "pt"),
      keyheight = unit(7, "pt"),
      override.aes = list(size = 0, alpha = 0)
    )
  ) +
  umap_arial_text_min_8 +
  theme(
    legend.position = "bottom",
    legend.location = "panel",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_blank(),
    legend.text = ggtext::element_markdown(
      family = "Arial",
      size = 7,
      margin = margin(0, 0, 0, 0)
    ),
    legend.key = element_blank(),
    legend.key.width = unit(0, "pt"),
    legend.key.height = unit(7, "pt"),
    legend.spacing.x = unit(3, "pt"),
    legend.spacing.y = unit(0, "pt"),
    legend.margin = margin(t = 2, r = 0, b = 0, l = 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0, "pt"),
    plot.margin = margin(2, 2, 0, 2)
  )

figureED5b <- here::here(
  "fig_ed5_files",
  "figure_ED05b_pbmc_umap_condition_time.png"
)

ggsave(
  figureED5b,
  fig_ed5b,
  height = 3.8,
  width = 3.1,
  units = "in",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

knitr::include_graphics(figureED5b)
```

![](fig_ed5_files/figure_ED05b_pbmc_umap_condition_time.png)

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
      [1] IRanges_2.44.0          R.methodsS3_1.8.2       vroom_1.7.1            
      [4] nnet_7.3-20             goftest_1.2-3           Biostrings_2.78.0      
      [7] vctrs_0.7.3             ggtangle_0.1.3          spatstat.random_3.5-2  
     [10] digest_0.6.39           png_0.1-9               shape_1.4.6.1          
     [13] ggrepel_0.9.8           deldir_2.0-4            parallelly_1.48.0      
     [16] MASS_7.3-65             fontLiberation_0.1.0    reshape2_1.4.5         
     [19] foreach_1.5.2           httpuv_1.6.17           BiocGenerics_0.56.0    
     [22] qvalue_2.42.0           withr_3.0.3             xfun_0.61              
     [25] ggfun_0.2.1             survival_3.8-3          commonmark_2.0.0       
     [28] memoise_2.0.1           Seqinfo_1.0.0           gson_0.2.1             
     [31] systemfonts_1.3.2       ragg_1.5.2              tidytree_0.4.8         
     [34] zoo_1.9-1               GlobalOptions_0.1.4     pbapply_1.7-5          
     [37] R.oo_1.27.1             Formula_1.2-6           KEGGREST_1.50.0        
     [40] promises_1.5.0          otel_0.2.0              httr_1.4.9             
     [43] rstatix_1.1.0           globals_0.19.1          fitdistrplus_1.2-6     
     [46] rstudioapi_0.19.0       pan_2.0                 miniUI_0.1.2           
     [49] generics_0.1.4          DOSE_4.4.0              base64enc_0.1-6        
     [52] S4Vectors_0.48.1        polyclip_1.10-7         xtable_1.8-8           
     [55] doParallel_1.0.17       evaluate_1.0.5          hms_1.1.4              
     [58] glmnet_5.1              irlba_2.3.7             colorspace_2.1-3       
     [61] ROCR_1.0-12             reticulate_1.47.0       spatstat.data_3.1-9    
     [64] magrittr_2.0.5          lmtest_0.9-40           later_1.4.8            
     [67] viridis_0.6.5           ggtree_4.0.5            lattice_0.22-7         
     [70] spatstat.geom_3.8-3     future.apply_1.20.2     scattermore_1.2        
     [73] cowplot_1.2.0           matrixStats_1.5.0       RcppAnnoy_0.0.23       
     [76] pillar_1.11.1           nlme_3.1-168            iterators_1.0.14       
     [79] compiler_4.5.1          RSpectra_0.16-2         stringi_1.8.9          
     [82] jomo_2.7-6              tensor_1.5.1            minqa_1.2.8            
     [85] plyr_1.8.9              crayon_1.5.3            abind_1.4-8            
     [88] gridGraphics_0.5-1      ggtext_0.2.0            graphlayouts_1.2.5     
     [91] bit_4.6.0               fastmatch_1.1-8         codetools_0.2-20       
     [94] textshaping_1.0.5       GetoptLong_1.1.1        plotly_4.12.1          
     [97] mime_0.13               splines_4.5.1           markdown_2.0           
    [100] circlize_0.4.18         Rcpp_1.1.2              fastDummies_1.7.6      
    [103] tidydr_0.0.6            cellranger_1.1.0        gridtext_0.1.6         
    [106] knitr_1.52              blob_1.3.0              clue_0.3-68            
    [109] lme4_2.0-6              fs_2.1.0                listenv_1.0.0          
    [112] checkmate_2.3.4         Rdpack_2.6.6            ggsignif_0.6.4         
    [115] ggplotify_0.1.3         Matrix_1.7-3            statmod_1.5.2          
    [118] tzdb_0.5.0              tweenr_2.0.3            pkgconfig_2.0.3        
    [121] tools_4.5.1             cachem_1.1.0            rbibutils_2.4.1        
    [124] RSQLite_3.53.3          viridisLite_0.4.3       DBI_1.3.0              
    [127] fastmap_1.2.0           rmarkdown_2.32          scales_1.4.0           
    [130] ica_1.0-3               broom_1.0.13            dotCall64_1.2          
    [133] carData_3.0-6           RANN_2.6.3              rpart_4.1.24           
    [136] farver_2.1.2            reformulas_0.4.4        tidygraph_1.3.1        
    [139] scatterpie_0.2.6        yaml_2.3.12             foreign_0.8-90         
    [142] ggthemes_6.0.0          cli_3.6.6               stats4_4.5.1           
    [145] lifecycle_1.0.5         uwot_0.2.5              Biobase_2.70.0         
    [148] backports_1.5.1         BiocParallel_1.44.0     timechange_0.4.0       
    [151] gtable_0.3.6            rjson_0.2.23            ggridges_0.5.7         
    [154] progressr_1.0.0         parallel_4.5.1          ape_5.8-1              
    [157] jsonlite_2.0.0          RcppHNSW_0.7.0          mitml_0.4-5            
    [160] bit64_4.8.6             Rtsne_0.17              yulab.utils_0.2.5      
    [163] spatstat.utils_3.2-5    litedown_0.11           GOSemSim_2.36.0        
    [166] spatstat.univar_3.2-0   R.utils_2.13.0          lazyeval_0.2.3         
    [169] shiny_1.14.0            htmltools_0.5.9         enrichplot_1.30.5      
    [172] GO.db_3.22.0            sctransform_0.4.3       rappdirs_0.3.4         
    [175] glue_1.8.1              spam_2.11-4             XVector_0.50.0         
    [178] gdtools_0.5.1           rprojroot_2.1.1         treeio_1.34.0          
    [181] gridExtra_2.3.1         boot_1.3-31             igraph_2.3.4           
    [184] R6_2.6.1                ggiraph_0.9.6           labeling_0.4.3         
    [187] cluster_2.1.8.3         aplot_0.3.2             nloptr_2.2.1           
    [190] tidyselect_1.2.1        htmlTable_2.5.0         ggforce_0.5.0          
    [193] xml2_1.6.0              fontBitstreamVera_0.1.1 car_3.1-5              
    [196] AnnotationDbi_1.72.0    future_1.76.0           KernSmooth_2.23-26     
    [199] S7_0.2.2                fontquiver_0.2.1        data.table_1.18.6.1    
    [202] htmlwidgets_1.6.4       fgsea_1.36.2            RColorBrewer_1.1-3     
    [205] rlang_1.3.0             spatstat.sparse_3.2-0   spatstat.explore_3.8-3 
    [208] ggnewscale_0.5.2

