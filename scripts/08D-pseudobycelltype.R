
out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/'
library(Seurat)
source('../../utils/r_utils.R')
source('../../utils/seurat_utils.R')



out1<-fp(out,'pseudobulk')

files=list.files('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/',
                 pattern = '.rds',full.names = TRUE)


for(file in files){
 ct=basename(file)|>tools::file_path_sans_ext()
 if(!file.exists(fp(out1,ps(ct,'_pseudobulk.csv.gz')))){
   message(ct)
   
   obj=readRDS(file)
   res<-GetPseudo(obj,group.by = 'individualID')
   
   fwrite(data.table(data.frame(res$mat),keep.rownames = 'gene'),fp(out1,ps(ct,'_pseudobulk.csv.gz')))
   fwrite(res$mtd,fp(out1,ps(ct,'_meta.csv')))
 }
 
 
}
