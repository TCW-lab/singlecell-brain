#ROSMAP_columbia
reticulate::use_virtualenv()
source('../../utils/r_utils.R')
out<-'../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/'
dir.create(out)
library(Seurat)
library(SingleCellExperiment)
# library(synapser)

#synLogin(authToken = '~/.synapseConfig')

#Simpleaf Quant####
out1<-fp(out,'simpleaf_quant')
dir.create(out1)

index_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/'
simplindex_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/simpleaf_91bp/'
inp='/projectnb//tcwlab/ShareSpace/ROSMAP_Exp2/fastqs/'
dir.create(inp)

syn_mtd<-synapserutils::walk("syn51123517")

syn_mtd<-as.list(syn_mtd)

syn_mtd<-rbindlist(lapply(syn_mtd[[1]][[3]], function(l){
  return(data.table(filename=l[[1]],syn_id=l[[2]]))
}))

syn_mtd[,library_id:=str_split(filename,'_Broad|_NYGC',simplify = T)[,1]]
syn_mtd[!str_detect(library_id,'^[0-9]+')]
syn_mtd[is.na(library_id)]
table(syn_mtd$library_id)
syn_mtd[,fastq_id:=str_remove(filename,'_S[0-9]+_L0[0-9]+_[RI12]+_0[0-9]+\\.fastq\\.gz')]

syn_mtd[,individualID:=str_extract(fastq_id,'R[0-9]+')]
syn_mtd[!is.na(individualID)]
syn_mtd[,filepath:=fp(inp,filename)]
syn_mtd[,read_type:=str_extract(filename,'_[RI12]+_')|>str_remove_all('_')]

#do not need the I1/I2
syn_mtd<-syn_mtd[read_type%in%c('R1','R2')]
fwrite(syn_mtd,'~/tcwlab/ShareSpace/ROSMAP_Exp2/synapse_metadata.csv.gz')

syn_mtd<-fread('~/tcwlab/ShareSpace/ROSMAP_Exp2/synapse_metadata.csv.gz')

#get 1
s=unique(syn_mtd$library_id)[1]
fastqs<-sapply(syn_mtd[library_id==s]$syn_id, function(syn){
  syn_dn<-paste('synapse get -r',syn,
                '--downloadLocation',inp)
  system(syn_dn)
  return(syn_mtd[syn_id==syn]$filepath)
  
})

syn_mtd[library_id==s,file.exists(filepath)]
syn_mtd[library_id==s&read_type=='R2',system(paste('zcat',filepath[1],'>','head -n 100'))]


quant<-paste('simpleaf quant',
             '--reads1',paste(syn_mtd[library_id==s][read_type=='R1']$filepath,collapse = ','),
             '--reads2',paste(syn_mtd[library_id==s][read_type=='R2']$filepath,collapse = ','),
             '--threads',16,
             '--index',fp(simplindex_dir,'index'),
             '--chemistry','10xv3',
             '--resolution','cr-like',
             '--unfiltered-pl',
             '--expected-ori fw',
             '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
             '--output',out1)
CreateJobFile(quant,file = 'scripts/08A-quant_simpleaf_onesample.qsub',nThreads = 16,
              micromamba_env = 'simpleaf')
RunQsub('scripts/08A-quant_simpleaf_onesample.qsub',wait_for = 'index',job_name = 'quant')

#for all
#filter those with both nygc and broad, keep nygc

syn_mtd[,rad:=fp(out1,library_id,'af_map','map.rad')]
syn_mtd[,radcol:=fp(out1,library_id,'af_quant','map.collated.rad')]
fwrite(syn_mtd,fp(out,'synapse_metadata.csv.gz'))

syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))

quants_cmds<-lapply(unique(syn_mtd$library_id), function(l){
  
  syn_dns<-sapply(syn_mtd[library_id==l]$syn_id, function(syn){
    syn_dn<-paste('synapse get -r',syn,
                  '--downloadLocation',inp)
    return(syn_dn)
    
  })
  
  
  quant<-paste('simpleaf quant',
               '--reads1',paste(syn_mtd[library_id==l][read_type=='R1']$filepath,collapse = ','),
               '--reads2',paste(syn_mtd[library_id==l][read_type=='R2']$filepath,collapse = ','),
               '--threads',16,
               '--index',fp(simplindex_dir,'index'),
               '--chemistry','10xv3',
               '--resolution','cr-like',
               '--unfiltered-pl',
               '--expected-ori fw',
               '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
               '--output',fp(out1,l))
  
  syn_rms<-paste('rm',paste(syn_mtd[library_id==l]$filepath,collapse = ' '))
  rad_rm<-paste('rm',paste(unique(syn_mtd[library_id==l]$rad),collapse = ' '))
  radcol_rm<-paste('rm',paste(unique(syn_mtd[library_id==l]$radcol),collapse = ' '))
  
  
  return(c(syn_dns,quant,syn_rms,rad_rm,radcol_rm))
})
syn_mtd[library_id=='201207-B63-B']

names(quants_cmds)<-unique(syn_mtd$library_id)
length(quants_cmds)
CreateJobFile(quants_cmds,file = 'scripts/08A-quant_simpleaf_allsamples.qsub',nThreads = 16,
              micromamba_env = 'simpleaf',parallelize = T,maxChildJobs = 30)
RunQsub('scripts/08A-quant_simpleaf_allsamples.qsub',wait_for = 'quant',job_name = 'quant_all')


syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))
syn_mtd[,quant:=dirname(radcol)]
syn_mtd[file.exists(quant)]
syn_mtd[!file.exists(quant)]

syn_mtd[,platform:=str_extract(filename,'NYGC|Broad')]

syn_mtd[!file.exists(quant)][,.(library_id,platform)]|>table()

#rerun failed
quants_cmds<-lapply(unique(syn_mtd[!file.exists(quant)]$library_id), function(l){
  
  syn_dns<-sapply(syn_mtd[library_id==l]$syn_id, function(syn){
    syn_dn<-paste('synapse get -r',syn,
                  '--downloadLocation',inp)
    return(syn_dn)
    
  })
  
  
  quant<-paste('simpleaf quant',
               '--reads1',paste(syn_mtd[library_id==l][read_type=='R1']$filepath,collapse = ','),
               '--reads2',paste(syn_mtd[library_id==l][read_type=='R2']$filepath,collapse = ','),
               '--threads',27,
               '--index',fp(simplindex_dir,'index'),
               '--chemistry','10xv3',
               '--resolution','cr-like',
               '--unfiltered-pl',
               '--expected-ori fw',
               '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
               '--output',fp(out1,l))
  
  syn_rms<-paste('rm',paste(syn_mtd[library_id==l]$filepath,collapse = ' '))
  rad_rm<-paste('rm',paste(unique(syn_mtd[library_id==l]$rad),collapse = ' '))
  radcol_rm<-paste('rm',paste(unique(syn_mtd[library_id==l]$radcol),collapse = ' '))
  
  
  return(c(syn_dns,quant,syn_rms,rad_rm,radcol_rm))
})
syn_mtd[library_id=='201207-B63-B']

names(quants_cmds)<-unique(syn_mtd[!file.exists(quant)]$library_id)
length(quants_cmds)
CreateJobFile(quants_cmds,file = 'scripts/08A-quant_simpleaf_failedsamples.qsub',nThreads = 27,
              micromamba_env = 'simpleaf',parallelize = T,maxChildJobs = 12)
RunQsub('scripts/08A-quant_simpleaf_failedsamples.qsub',wait_for = 'quant',job_name = 'quant_all')


#annotate data with SEA annotated MIT rosmap ####

out1<-fp(out,'seurat_objects')
dir.create(out1)


syn_mtd[library_id=='200305-B15-A']
mtl<-unique(syn_mtd[,.(library_id,radcol)])
mtl[,quant:=dirname(radcol)]
mtl[!file.exists(quant)]#the 8 that are sequenced in 

list.dirs('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/simpleaf_quant/',recursive = F)

quants<-mtl[file.exists(quant)]$quant

#for 1

q=quants[1]
print(q)
l=basename(dirname(q))
print(l)
f<-fp(out1,paste0(l,'.rds'))
sce <- fishpond::loadFry(q,outputFormat = 'snRNA')
counts<-counts(sce)
# counts<-counts[rownames(counts)!='CPG2',]
dim(counts)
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

objf<-subset(obj,nCount_RNA>1000&nFeature_RNA>800)
VlnPlot(objf,c('percent.mt'),y.max = 15)

VlnPlot(objf,c('nFeature_RNA','nCount_RNA','percent.mt'),pt.size = 0)


objf<-subset(objf,percent.mt<10)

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
VlnPlot(objf,c('prediction.score.max'),
        pt.size = 0,group.by='predicted.id')

objf <- subset(objf, prediction.score.max>0.6)

VlnPlot(objf,c('nFeature_RNA','nCount_RNA','percent.mt'),pt.size = 0,group.by = 'predicted.id')
VlnPlot(objf,c('percent.mt'),group.by = 'predicted.id')

#check integration OK
objf<-ScaleData(objf)
objf<-FindVariableFeatures(objf)
objf<-RunPCA(objf)
objf<-RunUMAP(objf,dims=1:30)


DimPlot(objf,label=T,group.by=c('predicted.id','individualID'))+NoLegend()
VlnPlot(objf,group.by='predicted.id',features = 'prediction.score.max')
#ok
# how much different from their annot ?
mtda<-fread('~/tcwlab/ShareSpace/ROSMAP_Exp2/cell-annotation.n437.csv')

intersect(mtda[batch==l]$cell,colnames(objf))#11k/15k
intersect(mtda[batch==l]$cell,colnames(obj))#13k/15k
mtda[batch==l&!cell%in%colnames(obj)]$individualID|>table()#R7047807 sample is lacking in mapping file
#it is ok we skip this sample
table(mtda[batch==l&!cell%in%colnames(objf)]$cell.type)
table(mtda[batch==l&!cell%in%colnames(objf)]$individualID)
VlnPlot(objf,c('nFeature_RNA','nCount_RNA','percent.mt'),group.by = 'individualID')

objf <- AddMetaData(objf, metadata = data.frame(mtda[batch==l],row.names = 'cell'))
objf<-ScaleData(objf)
objf<-FindVariableFeatures(objf)
objf<-RunPCA(objf)
objf<-RunUMAP(objf,dims = 1:30)
DimPlot(objf,group.by = c('predicted.id','cell.type'))

#for all
mtl[,seurat_obj:=paste0('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/seurat_objects/',library_id,'.rds')]
quants<-mtl[dir.exists(quant)&!file.exists(seurat_obj)]$quant
#run 08A
CreateJobForRfile('scripts/08A-transfer_sea_labels.R',
                  args = list(quants),parallelize = T,nThreads = 16,
                  maxChildJobs = 12)
RunQsub(wait_for = 'quant_all')

obj<-readRDS('../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/seurat_objects/191121-B6.rds')
obj[[]]|>unique()
table(obj$individualID)


#get full annotated metadata
CreateJobForRfile('scripts/08C-bindmeta.R',nThreads = 28)
RunQsub(wait_for = 'transfer_sea_la')


mtd<-fread(fp(out,'cell_metadata_reqc.csv.gz'))
mtd<-mtd[prediction.score.max>0.6]

# create seurat object per cell type
#run 08B

celltypes<-mtd[n.cells.ct>=20]$predicted.id|>unique()
celltypes<-celltypes[!(make.names(celltypes)%in%tools::file_path_sans_ext(list.files(out)))]

CreateJobForRfile('../singlecell-brain/scripts/08B-percelltype_object.R',args = list(celltypes),nThreads = 16)
RunQsub(job_name = 'ctColum',wait_for = 'bindmeta.qsub')

#pseudobulk per cell type 
out1<-fp(out,'pseudobulk')
dir.create(out1)
GetPseudoColumbia<-function(file){
  
  ctobj<-readRDS(file)
  
  mtd<-data.table(ctobj@meta.data,keep.rownames = 'cell_id')
  mts<-mtd[,.(avg.mt=mean(percent.mt),
              n.cells=.N),by='individualID']|>unique()
  pseudo_mat<-AggregateExpression(ctobj,group.by = 'individualID')$RNA
  
  
  return(list(mat=pseudo_mat,
              mtd=unique(mts[,-c('libraryID','libraryBatch')])))
  
}
#for 1 
file='../singlecell-brain/outputs/08-ROSMAP_Columbia_snRNA/Ast.rds'

res<-GetPseudoColumbia(file)

fwrite(data.table(data.frame(res$mat),keep.rownames = 'gene'),fp(out1,'Ast_pseudobulk.csv.gz'))
fwrite(res$mtd,fp(out1,'Ast_meta.csv'))


#for all
CreateJobForRfile('../singlecell-brain/scripts/08D-pseudobycelltype.R',nThreads = 16)
RunQsub(wait_for = 'ctColum',job_name = 'pseudobulk')




#SCTRansform norm
CreateJobForRfile('../singlecell-brain/scripts/08Ai-SCTnorm.R',
                  args = list(quants),parallelize = T,nThreads = 16,
                  maxChildJobs = 12)
RunQsub()
#get the full BPCells objects
CreateJobForRfile('../singlecell-brain/scripts/08Aii-AllCellsSCT.R',
                  nThreads = 28)
RunQsub()

#SCT based count and pseudobulk per cell type 
CreateJobForRfile('../singlecell-brain/scripts/08Db-pseudobycelltype_SCT.R',nThreads = 16)
RunQsub()

all<-readRDS('outputs/08-ROSMAP_Columbia_snRNA/all_cells_SCT.rds')
all
table(all$predicted.id)
oli<-subset(all,predicted.id=='Oli')
oli

#recap early sst depletion in AD ?
setnames(mtd,'predicted.id','cell_type')

clin<-fread('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/Metadata/ROSMAP_clinical.csv')
mtd<-merge(mtd,clin)

ggplot(mtd[cogdx%in%c(1,4)])+
  geom_boxplot(aes(x=cell_type,y=pct.ct,fill=cogdx>1))+
  scale_x_discrete(guide = guide_axis(angle = 60))+theme_bw()

unique(mtd$individualID)

mtd[,Class:=ifelse(str_detect(cell_type,'Exc|Inh'),'Neuronal','Glial'),by=c('individualID','cell_type')]
mtd[,n.cells:=.N,by=c('individualID','Class')]

mtd[,n.cells.ct:=.N,by=c('individualID','cell_type')]
mtd[,pct.ct:=.N/n.cells,by=c('individualID','cell_type')]
ggplot(mtd[cogdx%in%c(1,4)])+
  geom_boxplot(aes(x=cell_type,y=pct.ct,fill=cogdx>1))+
  scale_x_discrete(guide = guide_axis(angle = 60))+theme_bw()




