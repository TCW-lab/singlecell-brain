
out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/'
library(Seurat)
source('../../utils/r_utils.R')

GetPseudoColumbia<-function(file){
  
  ctobj<-readRDS(file)
  
  mtd<-data.table(ctobj@meta.data,keep.rownames = 'cell_id')
  mts<-mtd[,.(avg.mt=mean(percent.mt),
              n.cells=.N,
              med_umis=median(nCount_RNA),
              med_genes=median(nFeature_RNA)),by='individualID']|>unique()
  pseudo_mat<-AggregateExpression(ctobj,group.by = 'individualID')$RNA
  
  
  return(list(mat=pseudo_mat,
              mtd=unique(mts[,-c('libraryID','libraryBatch')])))
  
}

out1<-fp(out,'pseudobulk')

files=list.files('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/',
                 pattern = '.rds',full.names = TRUE)


for(file in files){
 ct=basename(file)|>tools::file_path_sans_ext()
 res<-GetPseudoColumbia(file)
 
 fwrite(data.table(data.frame(res$mat),keep.rownames = 'gene'),fp(out1,ps(ct,'_pseudobulk.csv.gz')))
 fwrite(res$mtd,fp(out1,ps(ct,'_meta.csv')))
 
}
