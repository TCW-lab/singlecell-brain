
options(future.globals.maxSize = 10*1000 * 1024^2) #10GB

library(BPCells)
library(Seurat)
source('../../utils/r_utils.R')

out='outputs/06-ROSMAP_MIT_snRNA/reprocessing/'
seu_dir='outputs/06-ROSMAP_MIT_snRNA/reprocessing/seurat_objects_SCT/'
bpdir=fp(seu_dir,'BPCells')
dir.create(bpdir)

mtl<-fread(fp(out,'synapse_metadata.csv.gz')[,.(libraryID,individualID)])|>unique()



files<-list.files(seu_dir,full.names = TRUE,pattern = '.rds')
obj.list<-lapply(files, function(file){
  bpdir1=fp(bpdir,str_remove(basename(file),'.rds'))
  obj=readRDS(file)
  
  if(!dir.exists(bpdir1)){
    message(ncol(obj),' cells')
    counts<-convert_matrix_type(LayerData(obj[['SCT']],'counts'),type='uint32_t')
    
    write_matrix_dir(
      mat = counts,
      dir = bpdir1,
      overwrite = TRUE)
    
  }

  mat<-open_matrix_dir(dir =bpdir1)
  newobj=CreateSeuratObject(mat,meta.data = obj@meta.data,assay = 'SCT')
  newobj<-SetAssayData(newobj,layer = 'data',new.data =log1p(mat) )
  
  lib<-str_remove(basename(file),'.rds')
  newobj$libraryID<-lib
  newobj$individualID<-mtl[libraryID==lib]$individualID
  
  return(newobj)
  
})

sctobj<-merge(obj.list[[1]],obj.list[2:length(obj.list)])

saveRDS(sctobj,fp(out,'all_cells_SCT.rds'))