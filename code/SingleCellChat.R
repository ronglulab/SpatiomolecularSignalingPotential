library(Seurat)
library(CellChat)
library(Matrix)

options(Seurat.object.assay.version = "v5")

get_blood_and_immune <- function(){
  # READ IN THE NICHE CELL DATA (https://www.nature.com/articles/s41556-019-0439-6)
  
  load(paste("NicheData10x.rda", sep=""))
  NicheData10x <- UpdateSeuratObject(NicheData10x)
  true_bm <- subset(x = NicheData10x, idents = c('B cell',
                                                 'Dendritic cells',
                                                 'Eo/Baso prog.',
                                                 'Ery prog.',
                                                 'Ery/Mk prog.',
                                                 'Erythroblasts',
                                                 'Gran/Mono prog.',
                                                 'LMPPs',
                                                 'Mk prog.',
                                                 'Mono prog.',
                                                 'Monocytes',
                                                 'NK cells',
                                                 'Neutro prog.',
                                                 'Neutrophils',
                                                 'T cells',
                                                 'large pre-B.',
                                                 'pro-B',
                                                 'small pre-B.'))
  return(true_bm)
}

get_bone_marrow_niche <- function(){
  # https://www.frontiersin.org/articles/10.3389/fcell.2021.622519/full#h4
  
  gNiche_seurat <- readRDS("bone-marrow-seurat.rds")
  Idents(gNiche_seurat) <- "labelsimple"
  #gNiche_seurat <- subset(x = gNiche_seurat, idents = c("MSPC-Adipo","MSPC-Osteo"))
  gNiche_seurat <- subset(x = gNiche_seurat, idents = c("Chondrocytes","EC-Arteriar","EC-Arteriolar","EC-Sinusoidal",
                                                        "Fibroblasts","MSPC-Adipo","MSPC-Osteo","Myofibroblasts","Osteo",         
                                                        "Osteoblasts","Pericytes","Schwann-cells","Smooth-muscle" ))
  # C Chondrocytes EC-Arteriar EC-Arteriolar EC-Sinusoidal Fibroblasts MSPC-Adipo MSPC-Osteo Myofibroblasts Osteo Osteoblasts Pericytes Schwann-cells Smooth-muscle
  # Do I need to keep C? Cycling?
  #gNiche_seurat = subset(x = gNiche_seurat, downsample = 200)
  gNiche_seurat@assays$RNA@counts = gNiche_seurat@assays$RNA@data
  DefaultAssay(gNiche_seurat) <- "RNA"
  return(gNiche_seurat)
}

get_specific_hspc_metacell <- function(seurat_obj, hspc_type){
  
  
  
  hspc_seurat <- subset(seurat_obj, idents=hspc_type)
  
  
  hspc_seurat <- NormalizeData(hspc_seurat)
  
  hspc_seurat <- FindVariableFeatures(hspc_seurat, nfeatures = 2000)
  hspc_seurat <- ScaleData(hspc_seurat)
  
  hspc_seurat <- RunPCA(hspc_seurat, npcs = 50, verbose=F)
  hspc_seurat <- RunUMAP(hspc_seurat, reduction = "pca", dims = c(1:30), n.neighbors = 30, verbose = F)
  
  
  # DO THE METACELL CALCULATION HERE
  #
  #
  metacells = SuperCell::SCimplify(Seurat::GetAssayData(hspc_seurat, layer = 'scale.data'),
                                   k.knn = 30,
                                   gamma = 20, # average number of singe cells in a metacell...
                                   n.pc = 50,
                                   genes.use = Seurat::VariableFeatures(hspc_seurat))
  #
  metacells.GE <- SuperCell::supercell_GE(Seurat::GetAssayData(hspc_seurat, layer = 'counts'),
                               metacells$membership,
                               mode = 'sum')
  #
  #
  colnames(metacells.GE) <- as.character(1:ncol(metacells.GE))
  metacells.seurat <- CreateSeuratObject(counts = metacells.GE,
                                         meta.data = data.frame(size = as.vector(table(metacells$membership))))
  #
  #
  metacells.seurat@misc$cell_membership <- data.frame(row.names = names(metacells$membership),
                                                      membership = metacells$membership)
  #
  #
  metacells.seurat@misc$var_features <- metacells$genes.use
  
  metacells.seurat <- subset(metacells.seurat, size >= 10)
  
  metacells.seurat <- subset(metacells.seurat, downsample = 500)
  
  Idents(metacells.seurat) <- seq(1,500)
  
  return(metacells.seurat)
  
}

setup_cellchat <- function(dataset, varfeatpath){
  cellchat <- createCellChat(object = dataset, assay = 'RNA')
  CellChatDB <- CellChatDB.mouse
  cellchat@DB <- CellChatDB
  #CellChatDB.use = subsetDB(CellChatDB, search = c("NOTCH", "IL7"), key = "pathway_name")
  #cellchat@DB = CellChatDB.use
  cellchat <- subsetData(cellchat)
  
  
  load(varfeatpath)
  cellchat@var.features = varfeats
  rm(varfeats)
  #cellchat <- identifyOverExpressedGenes(cellchat)
  gc()
  
  cellchat <- identifyOverExpressedInteractions(cellchat)
  
  return(cellchat)
}

# LOAD IN ALL SINGLE-CELL RNA-SEQ DATA
load("hspc_seurat.rda")
BloodAndImmune <- get_blood_and_immune()
BoneMarrowNiche <- get_bone_marrow_niche()

fix_counts <- function(obj) {
  counts <- GetAssayData(obj, assay = "RNA", layer = "data")
  counts <- as(counts, "dgCMatrix")
  obj[["RNA"]] <- CreateAssay5Object(counts = counts)
  obj
}

hspc <- fix_counts(hspc)
BoneMarrowNiche <- fix_counts(BoneMarrowNiche)
BloodAndImmune <- fix_counts(BloodAndImmune)

BloodAndImmune@meta.data$orig.ident <- BloodAndImmune@active.ident
BoneMarrowNiche@meta.data$orig.ident <- BoneMarrowNiche@active.ident

# 1 merge objects and process
merged_obj <- merge(hspc, y = c(BoneMarrowNiche, BloodAndImmune))
merged_obj <- NormalizeData(merged_obj) |> FindVariableFeatures() |> ScaleData() |> RunPCA()

# 2 integrate (RPCA)
integrated_obj <- IntegrateLayers(
  object = merged_obj, method = RPCAIntegration,
  orig.reduction = "pca", new.reduction = "integrated.rpca"
)

# 3 downstream analysis
integrated_obj <- FindNeighbors(integrated_obj, reduction = "integrated.rpca", dims = 1:30) |> 
  FindClusters(resolution = 0.5) |> RunUMAP(reduction = "integrated.rpca", dims = 1:30)

integrated_obj@active.ident <- factor(integrated_obj$orig.ident)

DimPlot(integrated_obj, reduction = 'umap', group.by = 'orig.ident',
        label=TRUE, repel = TRUE, label.size = 4, raster = FALSE)


min(integrated_obj$nFeature_RNA)
max(integrated_obj$nFeature_RNA)
mean(integrated_obj$nFeature_RNA)

abundance = table(Idents(integrated_obj))
write.csv(abundance, "scRNAseq_population_abundance.csv")

CellChatDB <- CellChatDB.mouse
cellchat_gene_list <- CellChatDB$geneInfo$Symbol
int_gene_list <- rownames(integrated_obj)
overlapping_genes <- intersect(cellchat_gene_list, int_gene_list)

# SELECT HSPC TO DO CELLCHAT AT SINGLE-CELL LEVEL
hspc_for_single_cell = 'HSC'
single_cell_HSPC <- get_specific_hspc_metacell(integrated_obj, hspc_for_single_cell)
single_cell_HSPC <- NormalizeData(single_cell_HSPC)

All_bm_hspc <- merge(integrated_obj, single_cell_HSPC)

All_bm_hspc[['RNA']] <- JoinLayers(All_bm_hspc[['RNA']])

common.cells <- intersect(colnames(All_bm_hspc@assays$RNA$data), rownames(All_bm_hspc@meta.data))
expr <- All_bm_hspc@assays$RNA$data[, common.cells, drop = FALSE]
meta <- All_bm_hspc@meta.data[common.cells, , drop = FALSE]

rownames(All_bm_hspc@meta.data) <- colnames(All_bm_hspc@assays$RNA)

# SET UP CELLCHAT OBJECT
cellchat <- setup_cellchat(All_bm_hspc, "cellchat_varfeats.rda")
# REMOVE FILES YOU DON'T NEED, COMPUTING ACROSS THE CELLCHAT OBJECT WILL TAKE LOTS OF ROOM
rm(All_bm_hspc, hspc, BoneMarrowNiche, BloodAndImmune, single_cell_HSPC)
gc()

# COMPUTE COMMUNICATION ON THE CELLCHAT OBJECT
cellchat <- computeCommunProb(cellchat)
cellchat <- computeCommunProbPathway(cellchat)

# SAVE OBJECT
save(cellchat, 'complete_cellchat_obj.rda')



# EXTRACT PATHWAYS BY SIGNALING TYPE (I.E. T CELLS RECEIVING FROM SINGLE CELL HSPCs)
#------------------------------------------------------------------------------------------------------------------
col_name = c( "Chondrocytes","EC-Arteriar","EC-Arteriolar","EC-Sinusoidal", "Fibroblasts","MSPC-Adipo","MSPC-Osteo","Myofibroblasts","Osteo", "Osteoblasts","Pericytes","Schwann-cells","Smooth-muscle",
              'HSC', 'MPP', 'GMP', 'CLP', 'MEP', 'lin-', 'CMP',
              'B cell','Dendritic cells','Eo/Baso prog.','Ery prog.','Ery/Mk prog.','Erythroblasts','Gran/Mono prog.','LMPPs','Mk prog.','Mono prog.','Monocytes','NK cells','Neutro prog.','Neutrophils','T cells','large pre-B.','pro-B','small pre-B.'
)

for(cluster_type in col_name){
  
  filename = str_replace_all(cluster_type, "[[:punct:]]", "")
  num = colnames(cellchat@netP$prob[,,1])
  
  layer = -1
  for(i in num){
    
    if(grepl(cluster_type, i, fixed = TRUE)){
      layer = i
    }
    
  }
  

  hsc_sending = cellchat@netP$prob[,which(num == layer),]
  hsc_receiving = cellchat@netP$prob[which(num == layer),,]
  
  hsc_s_filename = paste("SINGLECELL_to_", filename, ".csv", sep= "")
  hsc_r_filename = paste(filename, "_to_SINGLECELL.csv", sep="")
  
  write.csv(hsc_sending, file = hsc_s_filename)
  write.csv(hsc_receiving, file = hsc_r_filename)
  
}






























