out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/objects_seaadcelltype'
dir.create(out)

source('../../utils/r_utils.R')
library(Seurat)

files=list.files('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/',full.names=TRUE,pattern='.rds')
mtd<-fread('~/tcwlab/ShareSpace/ROSMAP_Neuropatho/ROSMAP_clinical.csv')
mtd[,projid:=as.character(projid)]

min_cells=1000

mtdc<-rbindlist(lapply(files,function(f)data.table(readRDS(f)@meta.data,keep.rownames = 'bc')[,file:=f]))
mtdc[,n.ct.file:=.N,by=.(predicted.id,file)]

celltypes<-unique(mtdc[n.ct.file>min_cells]$predicted.id)


for(ct in celltypes){
  outfile=fp(out,paste0(make.names(ct),'.rds'))
  
  filesf=unique(mtdc[predicted.id==ct][n.ct.file>min_cells]$file)
  
  if(length(filesf>1)){
    objlist=lapply(filesf,function(file){
      obj<-subset(readRDS(file),predicted.id==ct)
      #add indID
      obj$individualID<-mtd[as.character(obj$projid),on='projid']$individualID
      return(obj)
      
      
    })
    
    obj=merge(objlist[[1]],objlist[2:length(objlist)])
    #obj<-JoinLayers(obj)
    
  }else if(length(filesf==1)){
      
    obj=subset(readRDS(filesf),predicted.id==ct)
      
      
  }
  
  saveRDS(obj,outfile)
  
}


