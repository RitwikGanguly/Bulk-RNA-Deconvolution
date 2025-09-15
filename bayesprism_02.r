# install.packages("devtools")

# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")

# if (!require("Biobase", quietly = TRUE))
#     BiocManager::install("Biobase")

# if (!require("devtools", quietly = TRUE))
#     install.packages("devtools")

# devtools::install_github("humengying0907/InstaPrism")

# install.packages("umap")

# install.packages("Seurat")

# install.packages("data.table")





################################## CODE Started ##################################################


# Load necessary libraries
# library(pbapply)
# pboptions(type = "txt", style = 3, char = "=")

### Start of the code ----------------- (time)

start_time <- Sys.time()


library(dplyr)
library(ggplot2)
library(tidyr)
library(readr)
library(Matrix)
library(tibble)
library(data.table)
library(InstaPrism)

print("=========== IMPORTING OF THE PACKAGES DONE =======================================")

# Check if bulk RNA file exists
file_path <- "/home/bernadettem/bernadettenotebook/bernadettem/Ritwik/ritwik/Foundation_model/cbio/molecular_data/mrna/brca_mbcproject_2022_rna_seq_v2_mrna.csv"
if (file.exists(file_path)) {
  print("File exists.")
} else {
  print("File does not exist.")
}

# Load the bulk RNA-seq file
print("Loading started of the bulk RNA seq file .........................")

# bulk = readRDS("../cbio/molecular_data/mrna/brca_mbcproject_wagle_2017_rna_seq_v2_mrna.csv")


bulk_rna <- read.csv(file_path)

# Process the bulk data
bulk <- bulk_rna %>% 
  select(sampleId, gene_hugoGeneSymbol, value) %>% 
  rename(Sample_ID = sampleId, gene_name = gene_hugoGeneSymbol, exp_value = value)



print("Loading completed bulk RNA seq file .................")

# Convert data to wide (pivoted) structure
print("Converting this to wide pivoted structure .......................................")

bulk_rna_seq_data <- bulk %>% 
  pivot_wider(id_cols = gene_name, names_from = Sample_ID, values_from = exp_value)

print("Conversion completed .............................................................")

print("Setting the gene name to the index col .........................")
bulk <- bulk_rna_seq_data %>% 
  column_to_rownames(var = "gene_name")

print("Bulk RNA data processing completed.")
print(paste("Bulk data dimensions (Genes x Samples):", nrow(bulk), "x", ncol(bulk)))


print("Setting completed .............................................................")


########## NEED TO UNCOMMENT FOR REFERENCE MATRIX PREPARE MANUALLY 01 ######################################################


# # Load cell metadata
# print("Loading of the cell metadata started ..............................................")

# cell_metadata <- read.csv("scrna_data/cell_metadata.csv", row.names = 1, stringsAsFactors = FALSE)

# print("Cell metadata completed .........................................................")

# # Load barcode
# print("Loading of the barcode started ..............................................")
# barcode <- read.table("scrna_data/barcodes.tsv", header = FALSE, stringsAsFactors = FALSE)$V1
# print("Barcode completed .........................................................")

# # Load features
# print("Loading of the feature started ..............................................")
# features <- read.table("scrna_data/features.tsv", header = FALSE, stringsAsFactors = FALSE)$V2
# print("Features completed .........................................................")

# # Load the raw matrix file
# print("Loading of the raw matrix file started ..............................................")
# raw_counts_df <- readMM("scrna_data/matrix.mtx")
# print("Raw matrix file completed ..............................................")

# rownames(raw_counts_df) <- features
# colnames(raw_counts_df) <- barcode

# # Verify dimensions and names
# print(paste("Number of barcodes loaded:", length(barcode)))
# print(paste("Number of metadata entries:", nrow(cell_metadata)))
# print(paste("Number of features loaded:", length(features)))
# print(paste("Dimensions of sparse raw counts matrix:", nrow(raw_counts_df), "genes x", ncol(raw_counts_df), "cells"))

######################## TILL THIS 01 #######################################################################################

print("Loading built-in InstaPrism reference for BRCA...")

reference_profile = tryCatch({
    InstaPrism_reference('BRCA')
}, error = function(e) {
    stop("Failed to load InstaPrism reference 'BRCA'. Error: ", e$message)
})


print(paste("Reference matrix dimensions (Genes x Cell States):",
                    nrow(reference_profile@phi.cs), "x", ncol(reference_profile@phi.cs)))


print("Cell Types in reference:")
print(names(reference_profile@map))
print("Cell States (first few):")
print(head(colnames(reference_profile@phi.cs)))

print("============================================================================================================")

print("Checking gene overlap between loaded reference and bulk data...")
ref_genes <- rownames(reference_profile@phi.cs)
bulk_genes <- rownames(bulk)
common_genes <- intersect(ref_genes, bulk_genes)
print(paste("Number of genes in reference:", length(ref_genes)))
print(paste("Number of genes in bulk data:", length(bulk_genes)))
print(paste("Number of common genes:", length(common_genes)))

print("============================================================================================================")

print("Checking for NA values in bulk data...")
if (any(is.na(bulk))) {
  print("NA values found in bulk data. Imputing with 0.0...")
  bulk[is.na(bulk)] <- 0.0
} else {
  print("No NA values found in bulk data. No imputation needed.")
}


########## NEED TO UNCOMMENT FOR REFERENCE MATRIX PREPARE MANUALLY 02 ######################################################

# # Intersect common cells
# print("Finding common cells between cell_metadata and raw_counts file .......................")
# common_cells <- intersect(rownames(cell_metadata), colnames(raw_counts_df))
# print("Common cells are ========> ")
# print(length(common_cells))
# cell_metadata <- cell_metadata[common_cells, ]
# raw_counts_df <- raw_counts_df[, common_cells]

# # Intersect common genes
# print("Finding common genes between features and raw_counts file .......................")
# common_genes <- intersect(features, rownames(raw_counts_df))
# print("Number of common genes are =============> ")
# print(length(common_genes))
# print("Common genes between the bulk RNA seq and the scRNA-seq:")
# print(length(intersect(features, rownames(bulk))))

# features <- features[features %in% common_genes]
# raw_counts_df <- raw_counts_df[common_genes, ]

# # Prepare the single-cell reference profile
# cell_type_col <- "celltype"
# cell_state_col <- "subcluster"
# if (!all(c(cell_type_col, cell_state_col) %in% colnames(cell_metadata))) {
#   stop("Error: 'celltype' and/or 'subcluster' columns not found in the cell metadata.")
# }

# print("Creating annotation dataframe with cell IDs, cell types, and cell states")
# annotation_df <- data.frame(
#   cell_id = rownames(cell_metadata),
#   cell_type = cell_metadata[[cell_type_col]],
#   cell_state = cell_metadata[[cell_state_col]]
# )

# print("Annotation dataframe loaded ..................................................")

# print("Loading of the REFERENCE MATRIX STARTED ......................................")
# reference_profile <- refPrepare(
#   sc_Expr = raw_counts_df,
#   cell.type.labels = annotation_df$cell_type,
#   cell.state.labels = annotation_df$cell_state
# )

# print("Reference matrix loaded ............................................................")

# # Check common genes between scRNA-seq and bulk RNA-seq data
# sc_genes <- rownames(raw_counts_df)
# bulk_genes <- rownames(bulk)
# print(paste("No of genes in scRNA seq data ==> ", length(sc_genes),
#             "No of genes in bulk RNA seq data ==> ", length(bulk_genes)))

# common_genes <- intersect(sc_genes, bulk_genes)
# print(paste("Number of common genes between scrna and bulk rna:", length(common_genes)))

# if (any(is.na(bulk))) {
#   print("NA values found. Imputing with 0.0...")
#   bulk[is.na(bulk)] <- 0.0
# } else {
#   print("No NA values found. No imputation needed.")
# }

######### TILL THIS 02 ###############################################################################

# Deconvolution
print("-----------------------------DECONVOLUTION STARTED -------------------------")

deconvolution_results = InstaPrism(
  bulk_Expr = bulk,                 # Pass the processed bulk data
  refPhi_cs = reference_profile,    # Pass the loaded reference object
  n.iter = 2000,                    # Number of iterations
  n.core = 8,                       # Number of cores for parallel processing
  verbose = TRUE,                   # Show progress and convergence info
  convergence.plot = TRUE,          # Generate convergence plots
  filter = TRUE,                    # Filter outlier genes (default = TRUE)
  outlier.cut = 0.01,               # Default threshold for outlier filtering
  outlier.fraction = 0.1            # Default fraction for outlier filtering
)

print("Saving the deconvolution object ..............")

saveRDS(deconvolution_results, file = "/home/bernadettem/bernadettenotebook/bernadettem/Ritwik/ritwik/Foundation_model/deconvolution/deconv_objects/brca_mbcproject_2022_wu_deconv.rds")



print("-----------------------------DECONVOLUTION COMPLETED -------------------------")

print("Extracting and saving cell type proportions per sample...")

## Per sample cell type proportion
cell_type_proportions <- deconvolution_results@Post.ini.ct@theta
# cell_type_proportions <- as.data.frame(cell_type_proportions)
# cell_type_proportions$cell_type <- rownames(cell_type_proportions)
# cell_type_proportions <- cell_type_proportions[, c("cell_type", setdiff(colnames(cell_type_proportions), "cell_type"))]
# write.csv(cell_type_proportions, "cell_type_proportions_deconv_1.csv", row.names = FALSE)

output_dir <- "/home/bernadettem/bernadettenotebook/bernadettem/Ritwik/ritwik/Foundation_model/deconvolution/deconvolved_expression_matrices"
pro_file = file.path(output_dir, "cell_type_proportion_brca_mbcproject_2022_wu.rds")

saveRDS(cell_type_proportions, file = pro_file)

print("Saved cell type proportion per sample ")

print("#########################################################################################################################")

print("------------------- EXTRACTING CELL TYPE SPECIFIC EXPRESSION ------------------")

all_cell_types <- names(deconvolution_results@map)
print(paste("Cell types found:", paste(all_cell_types, collapse=", ")))

reconstructed_Z_list <- list()
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  print(paste("Created directory:", output_dir))
} else {
  print(paste("Output directory already exists:", output_dir))
}

for (ct in all_cell_types) {
  print(paste("Reconstructing expression for cell type:", ct))

  Z_ct <- reconstruct_Z_ct_initial(
    InstaPrism_obj = deconvolution_results,
    cell.type.of.interest = ct,
    n.core = 6
  )

  reconstructed_Z_list[[ct]] <- Z_ct

  safe_ct_name <- gsub("[^a-zA-Z0-9_.-]", "_", ct)
  file_path_rds <- file.path(output_dir, paste0("Z_matrix_brca_mbcproject_2022_wu_ref_", safe_ct_name, ".rds"))
  saveRDS(Z_ct, file = file_path_rds)
  print(paste("Saved matrix for", ct, "to", file_path_rds))
}

print("---------------- EXTRACTION AND SAVING COMPLETED -----------------------------")


print("----------------------------- GENERATING 3D Z ARRAY ----------------------")

Z_array_3D <- get_Z_array(
  InstaPrism_obj = deconvolution_results,
  resolution = 'ct',
  n.core = 6
)

print("3D Z array dimensions (Samples x Genes x CellTypes):")
print(dim(Z_array_3D))

tensor_path = file.path(output_dir, "Z_array_3D_tensor_brca_mbcproject_2022_wu_ref_all.rds")

saveRDS(Z_array_3D, file = tensor_path)
print(paste("Saved the entire 3D Z array to:", tensor_path))

print("------------------- 3D Z ARRAY GENERATION COMPLETED -------------------------")

print("========================= SCRIPT FINISHED =========================")


### End of the code -----

end_time <- Sys.time()

total = end_time - start_time

print(paste("TOTAL TIME TAKEN FOR THE CODE: ", total))

