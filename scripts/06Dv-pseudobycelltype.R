
out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/'
library(Seurat)
source('../../utils/r_utils.R')
source('../../utils/seurat_utils.R')

options(future.globals.maxSize = 10e9)


out1<-fp(out,'pseudobulk')
dir.create(out1)

files=list.files('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/',
                 pattern = '.rds',full.names = TRUE)
files<-files[!str_detect(basename(files),'all')]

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
