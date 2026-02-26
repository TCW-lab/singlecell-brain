
out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/'
library(Seurat)
source('../../utils/r_utils.R')
source('../../utils/seurat5_utils.R')

options(future.globals.maxSize = 9e10)


out1<-fp(out,'pseudobulk_avg_SCT')
dir.create(out1)


files=list.files('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/seurat_objects_SCT/',
                 pattern = '.rds',full.names = TRUE)

mtl<-fread(fp(out,'synapse_metadata.csv.gz'))[,.(libraryID,individualID)]|>unique()


res_list<-lapply(files,function(file){
  lib=basename(file)|>tools::file_path_sans_ext()
  message(file)
  obj<-readRDS(file)
  
  obj$libraryID<-lib
  obj$individualID<-mtl[libraryID==lib]$individualID
  
  pseudo_mat<-AverageExpression(obj,assays = 'SCT',layer = 'data',group.by = c('individualID','predicted.id'))$SCT
  
  
  mtd<-data.table(obj@meta.data,keep.rownames = 'cell_id')
  mts<-mtd[,.(avg.mt=mean(percent.mt),
              n.cells=.N,
              med_umis=median(nCount_RNA),
              med_genes=median(nFeature_RNA)),by=c('individualID','predicted.id','libraryID')]|>unique()
  if(length(unique(mts$individualID))==1){
    
    colnames(pseudo_mat)<-paste(unique(mts$individualID),colnames(pseudo_mat),sep='_')
  }
  
  colnames(pseudo_mat)<-paste(lib,colnames(pseudo_mat),sep='_')
  
  
  return(list(pseudo_mat,mts))
  
  
})

mtdall<-rbindlist(lapply(res_list,function(x)x[[2]]))


common_features=Reduce(intersect,lapply(res_list,function(x)rownames(x[[1]])))
length(common_features)
matall<-do.call(cbind,lapply(res_list,function(x)x[[1]][common_features,]))



mtdall[,ind_ct:=paste(libraryID,individualID,str_replace_all(predicted.id,'_','-'),sep='_')]
mtdall[,ind_ct_corr:=make.names(ind_ct)]
#save one mat /mtd per cell type
celltypes=unique(mtdall$predicted.id)

for(ct in celltypes){
  message(ct)
  mtdct<-mtdall[predicted.id==ct]
  matct<-matall[,mtdct$ind_ct]
  #average the duplicated donors
  expr<-data.table(data.frame(matct),keep.rownames = 'gene')|>melt.data.table(id.vars = 'gene',variable.name = 'ind_ct_corr')
  expr<-merge(expr,mtdct,by='ind_ct_corr')
  expr<-expr[,value:=sum(value*n.cells)/sum(n.cells),by=c('individualID','gene')]|>unique(by=c('individualID','gene'))
  
  matdt<-dcast(expr,gene~individualID,value.var = 'value')
  
  fwrite(matdt,fp(out1,paste0('avg_expr_',make.names(ct),'.csv.gz')))
  fwrite(mtdct,fp(out1,paste0('metadata_',make.names(ct),'.csv')))
  
}

