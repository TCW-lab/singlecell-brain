source('../../utils/r_utils.R')
out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/'
dir.create(out)
library(Seurat)


mtd<-rbindlist(lapply(list.files('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing/seurat_objects/',
                                 pattern = '.rds',full.names = T),
                      function(f){
                        obj<-readRDS(f)
                        lid<-str_remove(basename(f),'.rds')
                        obj$libraryID<-lid
                        return(obj@meta.data|>data.table(keep.rownames = 'cell_id'))
                      }),fill = TRUE)

fwrite(mtd,fp(out,'cell_metadata_reqc.csv.gz'))
mtd<-fread(fp(out,'cell_metadata_reqc.csv.gz'))
mtd
#add individualID
syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))

mtd<-merge(mtd,unique(syn_mtd[,.(libraryID,individualID)]))
fwrite(mtd,fp(out,'cell_metadata_reqc.csv.gz'))
