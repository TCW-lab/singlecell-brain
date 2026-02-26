#ROSMAP_MIT
#reticulate::use_virtualenv()
source('../../utils/r_utils.R')
out<-'../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/reprocessing'
dir.create(out)
library(Seurat)
library(SingleCellExperiment)
library(synapser)

#synLogin(authToken = '~/.synapseConfig')

#Simpleaf Quant####
out1<-fp(out,'simpleaf_quant')
dir.create(out1)

index_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/'
simplindex_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/simpleaf_91bp/'
inp='/projectnb//tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snRNA-seq/fastqs/'



dir.create(inp,recursive = T)

syn_mtd<-synapserutils::walk("syn52362196")


syn_mtd<-as.list(syn_mtd)

syn_mtd<-rbindlist(lapply(syn_mtd[[1]][[3]], function(l){
  return(data.table(filename=l[[1]],syn_id=l[[2]]))
}))

syn_mtd[,libraryID:=str_split(filename,'_S',simplify = T)[,1]]

syn_mtd[,read_type:=str_extract(filename,'_[RI12]+_')|>str_remove_all('_')]
#syn_mtd[,fastq_id:=str_remove(filename,'_S[0-9]+_L0[0-9]+_[RI12]+_0[0-9]+\\.fastq\\.gz')]


#do not need the I1/I2
syn_mtd<-syn_mtd[read_type%in%c('R1','R2')]

syn_mtd[,filepath:=fp(inp,filename)]

synapser::synGetAnnotations(entity = 'syn52399222')

syn_mtd[,individualID:=synapser::synGetAnnotations(entity = syn_id[1])$individualID,by='libraryID']
syn_mtd[,specimenID:=synapser::synGetAnnotations(entity = syn_id[1])$specimenID,by='libraryID']

fwrite(syn_mtd,'~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snRNA-seq/synapse_metadata.csv.gz')

syn_mtd<-fread('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snRNA-seq/synapse_metadata.csv.gz')
#add sequencing mtd
mtdbs<-fread('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/Metadata/MIT_ROSMAP_Multiomics_assay_snRNAseq_metadata.csv')

#get 1
s=unique(syn_mtd$libraryID)[1]
fastqs<-sapply(syn_mtd[libraryID==s]$syn_id, function(syn){
  syn_dn<-paste('synapse get -r',syn,
                '--downloadLocation',inp)
  system(syn_dn)
  return(syn_mtd[syn_id==syn]$filepath)
  
})

syn_mtd[libraryID==s,file.exists(filepath)]

#check r2 length
syn_mtd[libraryID==s&read_type=='R2',{
  r2_len<-system(paste('zcat',filepath,'| head -n 50 | sed -n "2p" | wc -c'),intern = TRUE)|>as.numeric()
  r2_len-1
}]

#need create 98pb index 
index_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/'
simplindex98_dir='/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/simpleaf_index_98pb'

dir.create(simplindex98_dir)

index<-paste('simpleaf index',
             '--output',simplindex98_dir,
             '--fasta','/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/fasta/genome.fa',
             '--gtf','/projectnb/tcwlab/RefData/10XGenomics/refdata-gex-GRCh38-2020-A/genes/genes.gtf',
             '--rlen','98',
             '--use-piscem',
             '--threads',27)
CreateJobFile(index,file = 'scripts/06D0-simpleaf_index_98pb.qsub',nThreads = 28,micromamba_env = 'simpleaf')
RunQsub('scripts/06D0-simpleaf_index_98pb.qsub',job_name = 'index')



quant<-paste('simpleaf quant',
             '--reads1',paste(syn_mtd[libraryID==s][read_type=='R1']$filepath,collapse = ','),
             '--reads2',paste(syn_mtd[libraryID==s][read_type=='R2']$filepath,collapse = ','),
             '--threads',16,
             '--index',fp(simplindex_dir,'index'),
             '--chemistry','10xv3',
             '--resolution','cr-like',
             '--unfiltered-pl',
             '--expected-ori fw',
             '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
             '--output',out1)
CreateJobFile(quant,file = 'scripts/06Di-quant_simpleaf_onesample.qsub',nThreads = 16,
              micromamba_env = 'simpleaf')
RunQsub('scripts/06Di-quant_simpleaf_onesample.qsub',wait_for = 'index',job_name = 'quant')

#for all
#filter those with both nygc and broad, keep nygc

syn_mtd[,rad:=fp(out1,libraryID,'af_map','map.rad')]
syn_mtd[,radcol:=fp(out1,libraryID,'af_quant','map.collated.rad')]
fwrite(syn_mtd,fp(out,'synapse_metadata.csv.gz'))

syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))

quants_cmds<-lapply(unique(syn_mtd[libraryID!=s]$libraryID), function(l){
  
  syn_dns<-sapply(syn_mtd[libraryID==l]$syn_id, function(syn){
    syn_dn<-paste('synapse get -r',syn,
                  '--downloadLocation',inp)
    return(syn_dn)
    
  })
  
  
  quant<-paste('simpleaf quant',
               '--reads1',paste(syn_mtd[libraryID==l][read_type=='R1']$filepath,collapse = ','),
               '--reads2',paste(syn_mtd[libraryID==l][read_type=='R2']$filepath,collapse = ','),
               '--threads',16,
               '--index',fp(simplindex_dir,'index'),
               '--chemistry','10xv3',
               '--resolution','cr-like',
               '--unfiltered-pl',
               '--expected-ori fw',
               '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
               '--output',fp(out1,l))
  
  syn_rms<-paste('rm',paste(syn_mtd[libraryID==l]$filepath,collapse = ' '))
  rad_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$rad),collapse = ' '))
  radcol_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$radcol),collapse = ' '))
  
  
  return(c(syn_dns,quant,syn_rms,rad_rm,radcol_rm))
})
syn_mtd[libraryID=='201207-B63-B']

names(quants_cmds)<-unique(syn_mtd[libraryID!=s]$libraryID)
length(quants_cmds)#425 :o
CreateJobFile(quants_cmds,file = 'scripts/06Di-quant_simpleaf_allsamples.qsub',nThreads = 16,
              micromamba_env = 'simpleaf',parallelize = T,maxChildJobs = 30)
RunQsub('scripts/06Di-quant_simpleaf_allsamples.qsub',job_name = 'quant_all')


syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))
syn_mtd[,quant:=dirname(radcol)]

syn_mtd[file.exists(quant)]

# syn_mtd[,platform:=str_extract(filename,'NYGC|Broad')]
syn_mtd[!file.exists(quant)][,.(libraryID)]|>unique()

#rerun failed
quants_cmds<-lapply(unique(syn_mtd[!file.exists(quant)]$libraryID), function(l){
  
  syn_dns<-sapply(syn_mtd[libraryID==l]$syn_id, function(syn){
    syn_dn<-paste('synapse get -r',syn,
                  '--downloadLocation',inp)
    return(syn_dn)
    
  })
  
  
  quant<-paste('simpleaf quant',
               '--reads1',paste(syn_mtd[libraryID==l][read_type=='R1']$filepath,collapse = ','),
               '--reads2',paste(syn_mtd[libraryID==l][read_type=='R2']$filepath,collapse = ','),
               '--threads',16,
               '--index',fp(simplindex_dir,'index'),
               '--chemistry','10xv3',
               '--resolution','cr-like',
               '--unfiltered-pl',
               '--expected-ori fw',
               '--t2g-map',fp(simplindex_dir,'index','t2g_3col.tsv'),
               '--output',fp(out1,l))
  
  syn_rms<-paste('rm',paste(syn_mtd[libraryID==l]$filepath,collapse = ' '))
  rad_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$rad),collapse = ' '))
  radcol_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$radcol),collapse = ' '))
  
  
  return(c(syn_dns,quant,syn_rms,rad_rm,radcol_rm))
})

names(quants_cmds)<-unique(syn_mtd[!file.exists(quant)]$libraryID)
length(quants_cmds)
CreateJobFile(quants_cmds,file = 'scripts/06D-quant_simpleaf_failedsamples.qsub',nThreads = 16,
              micromamba_env = 'simpleaf',parallelize = T,maxChildJobs = 30)
RunQsub('scripts/06D-quant_simpleaf_failedsamples.qsub',wait_for = 'quant',
        job_name = 'quant_all')


#rerun for those with 0 cells detection (because R2 length was 98 instead of 91 AND v2 chemistry instread of v3)
syn_mtd[!file.exists(quant)][,.(libraryID)]|>unique()  #10

syn_mtd[file.size(fp(quant,'alevin','quants_mat_rows.txt'))==0][,.(libraryID)]|>unique()  #43


quants_cmds<-lapply(unique(syn_mtd[file.size(fp(quant,'alevin','quants_mat_rows.txt'))==0]$libraryID), function(l){
  
  syn_dns<-sapply(syn_mtd[libraryID==l]$syn_id, function(syn){
    syn_dn<-paste('synapse get -r',syn,
                  '--downloadLocation',inp)
    return(syn_dn)
    
  })
  
  #rm the previous attempt
  rmprev=paste('rm -rf',fp(out1,l))
  system(rmprev)
  quant<-paste('simpleaf quant',
               '--reads1',paste(syn_mtd[libraryID==l][read_type=='R1']$filepath,collapse = ','),
               '--reads2',paste(syn_mtd[libraryID==l][read_type=='R2']$filepath,collapse = ','),
               '--threads',16,
               '--index',fp(simplindex98_dir,'index'),
               '--chemistry','10xv2',
               '--resolution','cr-like',
               '--unfiltered-pl',
               '--expected-ori fw',
               '--t2g-map',fp(simplindex98_dir,'index','t2g_3col.tsv'),
               '--output',fp(out1,l))
  
  syn_rms<-paste('rm',paste(syn_mtd[libraryID==l]$filepath,collapse = ' '))
  rad_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$rad),collapse = ' '))
  radcol_rm<-paste('rm',paste(unique(syn_mtd[libraryID==l]$radcol),collapse = ' '))
  
  
  return(c(syn_dns,rmprev,quant,syn_rms,rad_rm,radcol_rm))
})

names(quants_cmds)<-unique(syn_mtd[file.size(fp(quant,'alevin','quants_mat_rows.txt'))==0]$libraryID)
length(quants_cmds)
CreateJobFile(quants_cmds,file = 'scripts/06D-quant_simpleaf_98readlength.qsub',nThreads = 16,
              micromamba_env = 'simpleaf',parallelize = T,maxChildJobs = 30)
RunQsub('scripts/06D-quant_simpleaf_98readlength.qsub',wait_for = 'index',
        job_name = 'quant_98')

syn_mtd[file.size(fp(quant,'alevin','quants_mat_rows.txt'))==0][,.(libraryID)]|>unique()  #43


#annotate data with SEA annotated MIT rosmap ####

out1<-fp(out,'seurat_objects')
dir.create(out1)


syn_mtd<-fread(fp(out,'synapse_metadata.csv.gz'))
syn_mtd[libraryID=='D19-8354']
mtl<-unique(syn_mtd[,.(libraryID,individualID,radcol)])
mtl[,quant:=dirname(radcol)]
mtl[!file.exists(quant)]#

quants<-mtl[file.exists(quant)]$quant
length(quants)#416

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

#Only those with >1000 UMIs/200 genes
obj[['percent.mt']]<-PercentageFeatureSet(obj,pattern = 'MT-')
VlnPlot(obj,c('nFeature_RNA','nCount_RNA','percent.mt'),log=TRUE,pt.size = 0)
VlnPlot(obj,c('percent.mt'),pt.size = 0,y.max = 10)

objf<-subset(obj,nCount_RNA>1000&nFeature_RNA>800)
VlnPlot(objf,c('percent.mt'),y.max = 15)

VlnPlot(objf,c('nFeature_RNA','nCount_RNA','percent.mt'),pt.size = 0)


objf<-subset(objf,percent.mt<10)

objf<-NormalizeData(objf)

#Transfer label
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

#check integration OK
objf<-ScaleData(objf)
objf<-FindVariableFeatures(objf)
objf<-RunPCA(objf)
objf<-RunUMAP(objf,dims=1:30)


DimPlot(objf,label=T,group.by=c('predicted.id','individualID'))+NoLegend()
VlnPlot(objf,group.by='predicted.id',features = 'prediction.score.max')
#ok

#for all
quants<-mtl[dir.exists(quant)]$quant

#run 08A
CreateJobForRfile('scripts/06Dii-transfer_sea_labels.R',
                  args = list(quants),parallelize = T,nThreads = 16,
                  maxChildJobs = 6)
RunQsub(wait_for = 'quant_98')

obj<-readRDS('../singlecell-brain/outputs/06-ROSMAP_MIT_snRNA/seurat_objects/D19-10914_10.rds')
obj[[]]|>unique()

#get SCTransform version
CreateJobForRfile('../singlecell-brain/scripts/06Diiib-SCTnorm.R',
                  args = list(quants),parallelize = T,nThreads = 16,
                  maxChildJobs = 12)
RunQsub()

#get the full BPCells objects

CreateJobForRfile('../singlecell-brain/scripts/06Diiic-AllCellsSCT.R',
                  nThreads = 28)
RunQsub()


#SCT based count and pseudobulk per cell type 
CreateJobForRfile('../singlecell-brain/scripts/06Diiid-pseudobycelltype_SCT.R',nThreads = 16)
RunQsub()




#get full annotated metadata
WaitQsub('scripts/06Dii-transfer_sea_labels_af_quant.qsub',jobid ='9556100' )
CreateJobForRfile('scripts/06Diii-bindmeta.R',
                  nThreads = 16)
RunQsub(wait_for = 'transfer_sea_la')

mtd<-fread(fp(out,'cell_metadata_reqc.csv.gz'))
unique(mtd$individualID)
unique(mtd$predicted.id)
mtd[,n.cells.ct:=.N,by=.(individualID,predicted.id)]
# create seurat object per cell type

celltypes<-mtd[n.cells.ct>=20]$predicted.id|>unique()
celltypes<-celltypes[!(make.names(celltypes)%in%tools::file_path_sans_ext(list.files(out)))]

CreateJobForRfile('../singlecell-brain/scripts/06Div-percelltype_object.R',args = list(celltypes),nThreads = 16)
RunQsub(job_name = 'ctMIT',wait_for = 'bindmeta.qsub')


# pseudobulk per cell type 
CreateJobForRfile('../singlecell-brain/scripts/06Dv-pseudobycelltype.R',nThreads = 16)
RunQsub(job_name = 'pseudoMIT',wait_for = 'ctMIT')



