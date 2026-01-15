#KEllis QCed count ChromHMM and in Peaks

out<-'../singlecell-brain/outputs/04N-EpigenomeEros_with_kellisQC/'
dir.create(out)


source('../../utils/r_utils.R')
library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(GenomicRanges)


CreateJobForRfile('scripts/04Ni-process_tss1cells.R',nThreads = 16)
RunQsub()
