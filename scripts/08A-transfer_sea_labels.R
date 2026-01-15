#!/usr/bin/env Rscript
options(future.globals.maxSize = 10*1000 * 1024^2) #10GB

args = commandArgs(trailingOnly=TRUE)
if (length(args)==0)stop("directory of the simpleaf quant need to be supplied", call.=FALSE)

source('../../utils/r_utils.R')
out<-'outputs/08-ROSMAP_Columbia_snRNA/'
dir.create(out)
library(Seurat)
library(SingleCellExperiment)
#annotate data with SEA annotated MIT rosmap 
out1<-fp(out,'seurat_objects')
dir.create(out1)




q=args[1]

message('treating: ',q)

l=basename(dirname(q))



sce <- fishpond::loadFry(q,outputFormat = 'snRNA')
counts<-counts(sce)
# counts<-counts[rownames(counts)!='CPG2',]

#put as gene_name
trans<-fread('~/tcwlab/RefData/10XGenomics/features_gene_id_gene_name.tsv')
counts<-counts[intersect(rownames(counts),trans[!duplicated(gene_name)]$gene_id),]
dim(counts)
rownames(counts)<-trans[rownames(counts),on='gene_id']$gene_name
obj<-CreateSeuratObject(counts)



#QC and preprocessing
#add metadata
mtd<-fread('~/tcwlab/RawData/RawRNAseq/Synapse/ROSMAP_metadata/ROSMAP_snRNAseq_demultiplexed_ID_mapping.csv')
mtd[,cell:=paste(libraryBatch,cellBarcode,sep='_')]
obj<-RenameCells(obj,add.cell.id = l)
obj<-RenameCells(obj,new.names = paste0(colnames(obj),'-1'))
head(colnames(obj))
cells<-intersect(mtd$cell,colnames(obj))
obj<-obj[,cells]
obj<-AddMetaData(obj,metadata = data.frame(mtd[cells,on='cell'],
                                           row.names = 'cell'))

#Only those with >1000 UMIs/200 genes
obj[['percent.mt']]<-PercentageFeatureSet(obj,pattern = 'MT-')
VlnPlot(obj,c('nFeature_RNA','nCount_RNA','percent.mt'),log=TRUE,pt.size = 0)
objf<-subset(obj,nCount_RNA>1000&nFeature_RNA>800&percent.mt<10)

objf<-NormalizeData(objf)

#Trasfer label
ref<-readRDS('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/ROSMAP_MIT_DLPFC_downsampled_representative.rds')
ref<-ref[,ref$cell_type!='Exc']
table(ref$cell_type)

dlpfc.anchors <- FindTransferAnchors(reference = ref, query = objf,
                                     dims = 1:50,
                                     reference.reduction = "pca")
predictions <- TransferData(anchorset = dlpfc.anchors, 
                            refdata = ref$cell_type,
                            dims = 1:50)
objf <- AddMetaData(objf, metadata = predictions)

head(objf[[]])

objf <- subset(objf, prediction.score.max>0.6)


saveRDS(objf,fp(out1,paste0(l,'.rds')))
