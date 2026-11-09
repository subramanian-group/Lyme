# Figure 6



# 6a

### Panel A: Skin scRNA-seq UMAP by Lesion Status

![](fig_6_files/figure_06a_skin_scrnaseq_umap_lesion_status.png)

# 6b

### Panel B: Skin Cell-Type Abundance Forest Plot

![](fig_6_files/figure-commonmark/figure6b_skin_abundance-1.png)

# 6c

                     sub_cluster n
    1                   Dividing 3
    2                       UNKN 2
    3               Arterial ECs 1
    4                     B Cell 1
    5                      Basal 1
    6                  CD1C+ DCs 1
    7                        CD4 1
    8                  CD4 Naive 1
    9                        CD8 1
    10               CLEC9A+ DCs 1
    11 CLEC9A+ DCs - Replicating 1
    12      Dividing Venular ECs 1
    13                    Fibro1 1
    14                    Fibro2 1
    15                    Fibro3 1
    16                    Fibro4 1
    17                    Fibro5 1
    18                    Fibro6 1
    19             IRS sebaceous 1
    20                LAMP3+ DCs 1
    21          Langerhans Cells 1
    22             Lymphatic ECs 1
    23  M1 Activated Macrophages 1
    24                      Mac1 1
    25                      Mac2 1
    26                Melanocyte 1
    27               Melanocytes 1
    28                  NK Cells 1
    29                  Neuronal 1
    30         Outer Root Sheath 1
    31                 Pericyte1 1
    32                 Pericyte2 1
    33             Proliferating 1
    34                Suprabasal 1
    35                    TCell1 1
    36                     Tregs 1
    37                     UNKN1 1
    38                     UNKN2 1
    39                   Unknown 1
    40                  Unknown1 1
    41                  Unknown2 1
    42               Venular ECs 1
    43                      vSMC 1

                      sub_cluster n
    1                Arterial ECs 1
    2                      B Cell 1
    3          Basal Keratinocyte 1
    4                   CD1C+ DCs 1
    5                   CD4 Naive 1
    6                  CD4 T Cell 1
    7                  CD8 T Cell 1
    8                 CLEC9A+ DCs 1
    9   CLEC9A+ DCs - Replicating 1
    10           Dividing Myocyte 1
    11            Dividing T Cell 1
    12       Dividing Venular ECs 1
    13                 Fibroblast 1
    14              IRS sebaceous 1
    15                 LAMP3+ DCs 1
    16           Langerhans Cells 1
    17              Lymphatic ECs 1
    18   M1 Activated Macrophages 1
    19                       Mac1 1
    20                       Mac2 1
    21                 Melanocyte 1
    22                Melanocytes 1
    23                   NK Cells 1
    24                   Neuronal 1
    25          Outer Root Sheath 1
    26                  Pericyte1 1
    27                  Pericyte2 1
    28 Proliferating Keratinocyte 1
    29    Suprabasal Keratinocyte 1
    30                     TCell1 1
    31                      Tregs 1
    32               UNKN Myocyte 1
    33                      UNKN1 1
    34                      UNKN2 1
    35                    Unknown 1
    36                   Unknown1 1
    37                   Unknown2 1
    38                Venular ECs 1
    39                       vSMC 1

### Panel C: Differential Marker Heatmap Across Skin Subclusters

![](fig_6_files/figure-commonmark/figure6c_marker_heatmap-1.png)

# 6d

### Exploratory KEGG Enzyme Differential Expression Volcano Plot

![](fig_6_files/figure-commonmark/enzymes_in_KEGG_2-1.png)

### Panel D: KEGG Enzyme Differential Expression Heatmap

![](fig_6_files/figure-commonmark/figure6d_enzyme_heatmap-1.png)

# 6e

### Public Expression Plot Functions

### Panel E: IDO1 Expression in Public PBMC and Skin Datasets

![](fig_6_files/figure_06e_public_pbmc_skin_ido1_expression_boxplot.png)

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

    other attached packages:
     [1] KEGGREST_1.50.0    xCell_1.1.0        lubridate_1.9.5    forcats_1.0.1     
     [5] stringr_1.6.0      purrr_1.2.2        readr_2.2.0        tidyverse_2.0.0   
     [9] Seurat_5.5.1       SeuratObject_5.4.0 sp_2.2-3           ggprism_1.0.7     
    [13] dplyr_1.2.1        tibble_3.3.1       tidyr_1.3.2        pheatmap_1.0.13   
    [17] ggpubr_1.0.0       Hmisc_5.3-0        patchwork_1.3.2    ggplotify_0.1.3   
    [21] ggplot2_4.0.3      RColorBrewer_1.1-3 venn_1.13          knitr_1.52        
    [25] limma_3.66.0      

    loaded via a namespace (and not attached):
      [1] fs_2.1.0                    matrixStats_1.5.0          
      [3] GSVA_2.4.9                  spatstat.sparse_3.2-0      
      [5] httr_1.4.9                  tools_4.5.1                
      [7] sctransform_0.4.3           backports_1.5.1            
      [9] R6_2.6.1                    HDF5Array_1.38.0           
     [11] uwot_0.2.5                  rhdf5filters_1.22.0        
     [13] withr_3.0.3                 gridExtra_2.3.1            
     [15] progressr_1.0.0             textshaping_1.0.5          
     [17] cli_3.6.6                   Biobase_2.70.0             
     [19] pacman_0.5.1                spatstat.explore_3.8-3     
     [21] fastDummies_1.7.6           labeling_0.4.3             
     [23] S7_0.2.2                    spatstat.data_3.1-9        
     [25] ggridges_0.5.7              pbapply_1.7-5              
     [27] systemfonts_1.3.2           yulab.utils_0.2.5          
     [29] foreign_0.8-90              parallelly_1.48.0          
     [31] rstudioapi_0.19.0           RSQLite_3.53.3             
     [33] generics_0.1.4              gridGraphics_0.5-1         
     [35] ica_1.0-3                   spatstat.random_3.5-2      
     [37] car_3.1-5                   Matrix_1.7-3               
     [39] S4Vectors_0.48.1            abind_1.4-8                
     [41] lifecycle_1.0.5             yaml_2.3.12                
     [43] carData_3.0-6               SummarizedExperiment_1.40.0
     [45] rhdf5_2.54.1                SparseArray_1.10.10        
     [47] Rtsne_0.17                  grid_4.5.1                 
     [49] blob_1.3.0                  promises_1.5.0             
     [51] crayon_1.5.3                miniUI_0.1.2               
     [53] lattice_0.22-7              beachmat_2.26.0            
     [55] cowplot_1.2.0               annotate_1.88.0            
     [57] magick_2.9.1                pillar_1.11.1              
     [59] GenomicRanges_1.62.1        rjson_0.2.23               
     [61] future.apply_1.20.2         admisc_0.41                
     [63] codetools_0.2-20            glue_1.8.1                 
     [65] spatstat.univar_3.2-0       memuse_4.2-3               
     [67] data.table_1.18.6.1         vctrs_0.7.3                
     [69] png_0.1-9                   spam_2.11-4                
     [71] gtable_0.3.6                cachem_1.1.0               
     [73] xfun_0.61                   S4Arrays_1.10.1            
     [75] mime_0.13                   pracma_2.4.6               
     [77] Seqinfo_1.0.0               survival_3.8-3             
     [79] SingleCellExperiment_1.32.0 statmod_1.5.2              
     [81] fitdistrplus_1.2-6          ROCR_1.0-12                
     [83] nlme_3.1-168                bit64_4.8.6                
     [85] RcppAnnoy_0.0.23            rprojroot_2.1.1            
     [87] irlba_2.3.7                 KernSmooth_2.23-26         
     [89] otel_0.2.0                  rpart_4.1.24               
     [91] colorspace_2.1-3            BiocGenerics_0.56.0        
     [93] DBI_1.3.0                   nnet_7.3-20                
     [95] DESeq2_1.50.2               tidyselect_1.2.1           
     [97] curl_8.0.0                  bit_4.6.0                  
     [99] compiler_4.5.1              graph_1.88.1               
    [101] htmlTable_2.5.0             h5mread_1.2.1              
    [103] DelayedArray_0.36.1         plotly_4.12.1              
    [105] checkmate_2.3.4             scales_1.4.0               
    [107] lmtest_0.9-40               rappdirs_0.3.4             
    [109] SpatialExperiment_1.20.0    digest_0.6.39              
    [111] goftest_1.2-3               spatstat.utils_3.2-5       
    [113] rmarkdown_2.32              XVector_0.50.0             
    [115] htmltools_0.5.9             pkgconfig_2.0.3            
    [117] base64enc_0.1-6             sparseMatrixStats_1.22.0   
    [119] MatrixGenerics_1.22.0       fastmap_1.2.0              
    [121] ggthemes_6.0.0              rlang_1.3.0                
    [123] htmlwidgets_1.6.4           shiny_1.14.0               
    [125] farver_2.1.2                zoo_1.9-1                  
    [127] jsonlite_2.0.0              BiocParallel_1.44.0        
    [129] BiocSingular_1.26.1         magrittr_2.0.5             
    [131] Formula_1.2-6               dotCall64_1.2              
    [133] Rhdf5lib_1.32.0             Rcpp_1.1.2                 
    [135] reticulate_1.47.0           stringi_1.8.9              
    [137] MASS_7.3-65                 org.Hs.eg.db_3.22.0        
    [139] plyr_1.8.9                  parallel_4.5.1             
    [141] listenv_1.0.0               ggrepel_0.9.8              
    [143] deldir_2.0-4                Biostrings_2.78.0          
    [145] splines_4.5.1               tensor_1.5.1               
    [147] hms_1.1.4                   locfit_1.5-9.12            
    [149] igraph_2.3.4                spatstat.geom_3.8-3        
    [151] ggsignif_0.6.4              RcppHNSW_0.7.0             
    [153] reshape2_1.4.5              stats4_4.5.1               
    [155] ScaledMatrix_1.18.0         XML_3.99-0.25              
    [157] evaluate_1.0.5              tzdb_0.5.0                 
    [159] httpuv_1.6.17               RANN_2.6.3                 
    [161] polyclip_1.10-7             future_1.76.0              
    [163] scattermore_1.2             rsvd_1.0.5                 
    [165] broom_1.0.13                xtable_1.8-8               
    [167] RSpectra_0.16-2             rstatix_1.1.0              
    [169] later_1.4.8                 ragg_1.5.2                 
    [171] viridisLite_0.4.3           memoise_2.0.1              
    [173] AnnotationDbi_1.72.0        IRanges_2.44.0             
    [175] cluster_2.1.8.3             timechange_0.4.0           
    [177] globals_0.19.1              GSEABase_1.72.0            
    [179] here_1.0.2                 

