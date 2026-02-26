#!/usr/bin/env Rscript
options(future.globals.maxSize = 10*1000 * 1024^2) #10GB

args = commandArgs(trailingOnly=TRUE)
if (length(args)==0)stop("directory of the simpleaf quant need to be supplied", call.=FALSE)

source('../../utils/r_utils.R')
out<-'outputs/06-ROSMAP_MIT_snRNA/reprocessing/'
dir.create(out)
library(Seurat)
library(SingleCellExperiment)
#SCTransform each library
inp<-fp(out,'seurat_objects')

out1<-fp(out,'seurat_objects_SCT')
dir.create(out1)




q=args[1]

message('treating: ',q)

l=basename(dirname(q))



objf<-readRDS(fp(inp,paste0(l,'.rds')))

objf<-SCTransform(objf,conserve.memory=TRUE)

objf[['RNA']]<-NULL


saveRDS(objf,fp(out1,paste0(l,'.rds')))


