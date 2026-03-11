library(Seurat)
library(harmony)
library(dplyr)
rm(list=ls())

# 250618A_S1
S1 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_S1/')
S1 <- CreateSeuratObject(counts=S1, min.cells=3, min.features=200, project='S1')
S1@meta.data$orig.ident <- 'S1'
S1
# 250618A_S2
S2 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_S2/')
S2 <- CreateSeuratObject(counts=S2, min.cells=3, min.features=200, project='S2')
S2@meta.data$orig.ident <- 'S2'
S2
# 250618A_S3
S3 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_S3/')
S3 <- CreateSeuratObject(counts=S3, min.cells=3, min.features=200, project='S3')
S3@meta.data$orig.ident <- 'S3'
S3
#250618A_C1
C1 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_C1/')
C1 <- CreateSeuratObject(counts=C1, min.cells=3, min.features=200, project='C1')
C1@meta.data$orig.ident <- 'C1'
C1
#250618A_C2
C2 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_C2/')
C2 <- CreateSeuratObject(counts=C2, min.cells=3, min.features=200, project='C2')
C2@meta.data$orig.ident <- 'C2'
C2
#250618A_C3
C3 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_C3/')
C3 <- CreateSeuratObject(counts=C3, min.cells=3, min.features=200, project='C3')
C3@meta.data$orig.ident <- 'C3'
C3
#250618B_FL1
FL1 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618B_FL1/')
FL1 <- CreateSeuratObject(counts=FL1, min.cells=3, min.features=200, project='FL1')
FL1@meta.data$orig.ident <- 'FL1'
FL1
#250618A_FL2
FL2 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_FL2/')
FL2 <- CreateSeuratObject(counts=FL2, min.cells=3, min.features=200, project='FL2')
FL2@meta.data$orig.ident <- 'FL2'
FL2
#250618A_FL3
FL3 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_FL3/')
FL3 <- CreateSeuratObject(counts=FL3, min.cells=3, min.features=200, project='FL3')
FL3@meta.data$orig.ident <- 'FL3'
FL3
#250618A_FH1
FH1 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_FH1/')
FH1 <- CreateSeuratObject(counts=FH1, min.cells=3, min.features=200, project='FH1')
FH1@meta.data$orig.ident <- 'FH1'
FH1
#250618A_FH2
FH2 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_FH2/')
FH2<- CreateSeuratObject(counts=FH2, min.cells=3, min.features=200, project='FH2')
FH2@meta.data$orig.ident <- 'FH2'
FH2
#250618A_FH3
FH3 <- Read10X('/data1/lich/FLASH_brain_3m/Matrix_3m/250618A_FH3/')
FH3 <- CreateSeuratObject(counts=FH3, min.cells=3, min.features=200, project='FH3')
FH3@meta.data$orig.ident <- 'FH3'
FH3

brain.list <- list(S1, S2, S3, C1, C2, C3, FL1, FL2, FL3, FH1, FH2, FH3)

brain.list <- lapply(X = brain.list, FUN = function(x) {
	x <- RenameCells(x, add.cell.id = Project(x))
	x[["percent.mt"]] <- PercentageFeatureSet(x, pattern = "^mt-")
	Idents(x) <- 'orig.ident'
	x
})

saveRDS(brain.list, 'brain.list.mt.rds')
### QC
brain.list <- readRDS("brain.list.mt.rds")
plot.list <- lapply(X = brain.list, FUN = function(x) {
	VlnPlot(x, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
})
png('qc.png',width=30,height=30, units = "in", res=300)
cowplot::plot_grid(plotlist = plot.list,ncol=5)
dev.off()

brain.list <- lapply(X = brain.list, FUN = function(x) {
	x <- subset(x, subset = nFeature_RNA > 500 & nFeature_RNA < 7000 & nCount_RNA > 1000 & nCount_RNA < 50000 & percent.mt < 20)
	x
})

features <- SelectIntegrationFeatures(object.list = brain.list, nfeatures=3000)
length(features) 
features <- features[!startsWith(features,"Rps")] 
features <- features[!startsWith(features,"Rpl")] 
features <- features[!startsWith(features,"mt-")] 
features <- features[!startsWith(features,"Igh")] 
features <- features[!startsWith(features,"Igk")] 
features <- features[!startsWith(features,"Igl")]
length(features) 

brain.integrated <- merge(brain.list[[1]],y=brain.list[2:length(brain.list)],project="brain",merge.data=TRUE)
VariableFeatures(brain.integrated) <- features
brain.integrated <- NormalizeData(brain.integrated)
brain.integrated <- ScaleData(brain.integrated, vars.to.regress=c("percent.mt","nFeature_RNA","nCount_RNA"))
saveRDS(brain.integrated, 'brain.integrated.scale.rds')

brain.integrated <- RunPCA(brain.integrated, assay="RNA", features=features, npcs=50, verbose=FALSE)
brain.integrated <- RunHarmony(brain.integrated, group.by.vars="orig.ident", reduction.use="pca", dims.use=1:50, plot_convergence=TRUE)

### remember to normalized the RNA slot
saveRDS(brain.integrated,"brain.integrated.RunHarmony50.rds")
brain.integrated <- RunUMAP(brain.integrated, reduction = "harmony", dims = 1:50)
brain.integrated <- RunTSNE(brain.integrated, reduction = "harmony", dims = 1:50)
brain.integrated <- FindNeighbors(brain.integrated, reduction = "harmony", dims = 1:50)
brain.integrated <- FindClusters(brain.integrated, resolution = c(0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.2))
saveRDS(brain.integrated,"brain.integrated.harmony.rds")
