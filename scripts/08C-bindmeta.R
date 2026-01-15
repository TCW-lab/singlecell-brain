source('../../utils/r_utils.R')
out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/'
dir.create(out)
library(Seurat)


mtd<-rbindlist(lapply(list.files('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/seurat_objects/',
                                 pattern = '.rds',full.names = T),
                      function(f)readRDS(f)@meta.data|>data.table(keep.rownames = 'cell_id')),fill = TRUE)

fwrite(mtd,fp(out,'cell_metadata_reqc.csv.gz'))
mtd<-fread(fp(out,'cell_metadata_reqc.csv.gz'))
mtd[,n.cells:=.N,by=c('individualID')]
mtd[,n.cells.ct:=.N,by=c('individualID','predicted.id')]
mtd[,pct.ct:=.N/n.cells,by=c('individualID','predicted.id')]
fwrite(mtd,fp(out,'cell_metadata_reqc.csv.gz'))