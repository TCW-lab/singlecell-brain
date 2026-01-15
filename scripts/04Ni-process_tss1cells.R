#KEllis QCed count ChromHMM and in Peaks

out<-'../singlecell-brain/outputs/04N-EpigenomeEros_with_kellisQC/'
dir.create(out)


source('../../utils/r_utils.R')
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)
#first get cells to extract for each sample
#from their TSS1 QC object
obj<-readRDS('~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snATAC-seq/PeakMatrix.TSS1.rds')
mtd<-as.data.frame(obj@colData)|>data.table(keep.rownames='bc')
mtd[,donor_id:=str_extract(bc,'D[0-9]+-[0-9]+')]
donors<-mtd$donor_id|>unique()
fragments_dir='~/tcwlab/ShareSpace/MIT_ROSMAP_Multiomics/snATAC-seq/'
nfragments<-fread('outputs/04-ROSMAP_MIT_ATAC/n_fragment_per_barcode_alllibs.csv.gz')

brain.ref<-readRDS('outputs/04-ROSMAP_MIT_ATAC/brain_12best_samples_qc_celltype.rds')
peaks<-readRDS('outputs/04-ROSMAP_MIT_ATAC/perDonorGroups_celltype_peaks.rds')

DefaultAssay(brain.ref)<-'peaks'

peaks_mat<-FeatureMatrix(Fragments(brain.ref),
                         features =peaks,
                         process_n = 2000,
                         cells=colnames(brain.ref))

# peaks_mat<-peaks_mat[,str_remove(colnames(brain.ref),'D[0-9]+-[0-9]+_')]

brain.ref[["peaksDCT"]]<-CreateChromatinAssay(peaks_mat)
DefaultAssay(brain.ref)<-'peaksDCT'
brain.ref <- RunTFIDF(brain.ref)
brain.ref <- FindTopFeatures(brain.ref, min.cutoff = 'q0')
brain.ref <- RunSVD(object = brain.ref)


out1<-fp(out,'TSS1_QC_object')
dir.create(out1)

states<-fread('ref-data/chromHMM18states.csv')


for(donor in donors){
  
  file<-fp(fragments_dir,paste0(donor,'.fragments.tsv.gz'))
  
  
  #then extract from fragments file the reads corresponding to it
  #coutnt fragment falling in peaks
  fragments <- CreateFragmentObject(file)
  
  peaks_mat<-FeatureMatrix(fragments,
                           features =peaks,
                           process_n = 2000)

    #keep only Cells TSS>1 (present in Kellis PeakMatrix.TSS1.rds)
  cells<-mtd[donor_id==donor]$bc|>str_extract('[ATCG]+-1')
  
  peaks_matf<-peaks_mat[,cells]

  chrom_assay <- CreateChromatinAssay(
    counts = peaks_matf,
    sep = c("-", "-"),
    fragments = file
  )
  
  brain.sample <- CreateSeuratObject(
    counts = chrom_assay,
    assay = "peaksDCT"
    # meta.data = metadata
  )
  brain.sample$donor_id<-donor
  brain.sample$n_tot_fragments<-nfragments[libraryID==donor][colnames(brain.sample),on='cell_id']$N
  print(sum(is.na(brain.sample$n_tot_fragments)))
  
  #compute FRiP
  brain.sample$pct_frag_in_peaksDCT<- brain.sample$nCount_peaksDCT/brain.sample$n_tot_fragments
  
  
  # brain.sample <- RunTFIDF(brain.sample)
  # brain.sample <- FindTopFeatures(brain.sample, min.cutoff = 'q0')
  # brain.sample <- RunSVD(object = brain.sample)
  
  # find transfer anchors
  transfer.anchors <- FindTransferAnchors(
    reference = brain.ref,
    query = brain.sample,
    reference.reduction = "lsi",
    reduction = "lsiproject",
    dims = 2:30,reference.assay = 'peaksDCT'
  )
  
  # map query onto the reference dataset
  brain.sample <- TransferData(
    anchorset = transfer.anchors,
    reference = brain.ref,
    query = brain.sample,
    refdata = brain.ref$cell_type,
    weight.reduction ='lsiproject',
  )
  head(brain.sample[[]])
  
  brain.sample$cell_type<-brain.sample$predicted.id
  
  #save obj 

  
  saveRDS(brain.sample,fp(out1,ps(donor,'_signac_object.rds')))
  
  
  # compute ChromHMM
  for(s in states$state){
    message('state ',s)
    state<-fread(ps('ref-data/ChromHMM_brain_dlpfc/bed_file_per_state/state',s,'.bed.gz'),col.names = c('chr','start','end','state_name'))
    state_gr<-makeGRangesFromDataFrame(state)
    count<-FeatureMatrix(fragments,
                         features =state_gr,
                         process_n = 2000,
                         cells = colnames(brain.sample))|>colSums()
    brain.sample[[paste0('n',states[state==s]$name,'_ChromHMM')]]<-count
    
  }
  
  saveRDS(brain.sample,fp(out1,ps(donor,'_signac_object.rds')))
  
  
  
}

