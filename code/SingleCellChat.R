library(Seurat)
library(CellChat)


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
  metacells.GE <- supercell_GE(Seurat::GetAssayData(hspc_seurat, layer = 'counts'),
                               metacells$membership,
                               mode = 'average')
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
  cellchat <- createCellChat(object = dataset)
  CellChatDB <- updateCellChatDB()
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
  cellchat <- projectData(cellchat, PPI.mouse)
  
  return(cellchat)
}

# LOAD IN ALL SINGLE-CELL RNA-SEQ DATA
load("../data/scRNAseq/hspc_seurat.rda")
load("../data/scRNAseq/bloodAndImmune_seurat.rda")
load("../data/scRNAseq/boneMarrowNiche_seurat.rda")

# SELECT HSPC TO DO CELLCHAT AT SINGLE-CELL LEVEL
hspc_for_single_cell = 'HSC'
single_cell_HSPC <- get_specific_hspc_metacell(HSPC, hspc_for_single_cell)

# MERGE ALL DATA INTO ONE SEURAT OBJECT
bm_hspc <- merge(BoneMarrowNiche, HSPC)
bm_hspc_hm <- merge(bm_hspc, single_cell_HSPC)
All_bm_hspc <- merge(bm_hspc_hm, BloodAndImmune)

All_bm_hspc[['RNA']] <- JoinLayers(All_bm_hspc[['RNA']])

# NORMALIZE DATA
All_bm_hspc <- NormalizeData(All_bm_hspc)

# SET UP CELLCHAT OBJECT
cellchat <- setup_cellchat(All_bm_hspc, "../data/scRNAseq/varfeats/cellchat_varfeats.rda")
# REMOVE FILES YOU DON'T NEED, COMPUTING ACROSS THE CELLCHAT OBJECT WILL TAKE LOTS OF ROOM
rm(All_bm_hspc, bm_hspc, bm_hspc_hm, bm_niche, doi, hspc, true_bm)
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






























