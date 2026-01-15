#SEA_AD genotype
#from vcf get geno and impute if needed

out<-'outputs/09-SEAAD_genotype'
dir.create(out)
source('../../utils/r_utils.R')

vcf<-freadvcf('~/tcwlab/ShareSpace/SEA-AD/original/genotype/SEA_AD_SNPs_vcf.tar.gz',tar_compression = TRUE)
vcf
header<-freadvcf('~/tcwlab/ShareSpace/SEA-AD/original/genotype/SEA_AD_SNPs_vcf.tar.gz',
                 tar_compression = TRUE,only_header = T)
header


variants_valid <- vcf[`#CHROM` %in%1:22 & POS != 0 & grepl("[ATCG]", REF) & grepl("[ATCG]", ALT)]
variants_valid #0.9/1.9M

#get multiprobe variants:
variants_valid[,n.probe:=.N,.(`#CHROM`, `POS`)]
unique(variants_valid[n.probe>1],by=c("#CHROM","POS")) #29026
#keep best probe (rs>seq>GSA-rs>exm-rs>^TOP)

variants_valid[n.probe>1,probe_score:=ifelse(str_detect(ID,"^rs"),1,ifelse(str_detect(ID,"^seq"),2,ifelse(str_detect(ID,"^GSA-rs"),3,ifelse(str_detect(ID,"^exm-rs"),4,ifelse(str_detect(ID,"^TOP"),5,6))))),by=.(`#CHROM`,POS)]
table(variants_valid[n.probe>1]$probe_score)

variants_valid[n.probe>1,top.probe:=rank(probe_score)==1,by=.(`#CHROM`,POS)]
variants_valid[(top.probe)]
variants_valid_no_dup<-variants_valid[(n.probe==1)|(top.probe)]

#keep only one SNPs per pos
variants_valid_no_dup[,dup_pos:=duplicated(paste0(`#CHROM`,POS,sep="_"))]
variants_valid_no_dup[(dup_pos)]
variants_valid_no_dup<-variants_valid_no_dup[!(dup_pos)]
variants_valid_no_dup#919347

#save
fwritevcf(variants_valid_no_dup,fp(out,'SEA_AD_SNPs_vcf_probes_filtered.vcf.gz'),
          header ='~/tcwlab/ShareSpace/SEA-AD/original/genotype/SEA_AD_SNPs_vcf.tar.gz' )


#QC harmonization before imputation

#for all
plink<-paste('plink --vcf','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered.vcf.gz',
             '--make-bed -out','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered')
system(plink)
freq<-paste('plink --freq --bfile','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered',
            '--out','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered')
system(freq)

perl<-paste('perl','/projectnb/tcwlab/RefData/HRC/HRC-1000G-check-bim.pl',
            '-b','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered.bim',
            '-f','outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered.frq',
            '-r','/projectnb/tcwlab/RefData/HRC/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz',
            '-h')
system(perl)
runplink<-paste('sh','outputs/09-SEAAD_genotype/Run-plink.sh')
system(runplink)
 
clean<-paste('rm','outputs/09-SEAAD_genotype/TEMP*')
system(clean)
#bgzip
for(i in 1:22){
  system(paste('bgzip -f',paste0('outputs/09-SEAAD_genotype/SEA_AD_SNPs_vcf_probes_filtered-updated-chr',i,'.vcf')))
}


#TOPMED IMputation
out1<-fp(out,'imputed')
files<-list.files(out1,pattern = '.zip$',full.names = T)

for( file in files){
  system(paste('unzip -P cksQtw4VGFAAr3',file,
               '-d',out1))
}

system(paste0('rm ',out1,'/*.zip'))

#filter for R2>0.25 and MAF>0.005
#bcftools view -i 'INFO/TYPED=1 OR (INFO/R2 > 0.8 & INFO/MAF > 0.005)' input.vcf.gz -Oz -o filtered.vcf.gz

files<-list.files(out1,pattern = '.dose.vcf.gz$',full.names = T)
for( file in files){
  chr<-basename(file)|>str_extract('chr[0-9]+')
  
  index<-paste('bcftools index',file)
  system(index)
  filter<-paste('bcftools view --threads 4 -i "INFO/TYPED=1 | ( INFO/R2 > 0.25 & INFO/MAF > 0.005 )"',file,
               "-Oz -o",fp(out1,paste0(chr,'dose.filtered.vcf.gz')))
  system(filter)
  
  index2<-paste('bcftools index',fp(out1,paste0(chr,'dose.filtered.vcf.gz')))
  system(index2)
  
}
#concat
system(paste('bcftools concat',fp(out1,'chr*dose.filtered.vcf.gz'), '-Oz -o', fp(out1,'chrALL.dose.filtered.vcf.gz')))

#OR 
# vcffall<-rbindlist(lapply(files,function(f){
#   vcf<-freadvcf(f)
#   vcf[,genotyped:=str_detect(INFO,'ER2')]
#   vcf[,R2:=as.numeric(str_remove(str_extract(INFO,'R2=[0-9.]+'),'R2='))]
#   vcf[,MAF:=as.numeric(str_remove(str_extract(INFO,'MAF=[0-9.]+'),'MAF='))]
#   return(vcf[(genotyped)|(R2>0.25&MAF>0.005)])
# }))

vcf<-freadvcf('outputs/09-SEAAD_genotype/imputed/chrALL.dose.filtered.vcf.gz')
vcf[,genotyped:=str_detect(INFO,'ER2')]
vcf[,R2:=as.numeric(str_remove(str_extract(INFO,'R2=[0-9.]+'),'R2='))]
vcf[,MAF:=as.numeric(str_remove(str_extract(INFO,'MAF=[0-9.]+'),'MAF='))]
vcf
vcff<-vcf[(genotyped)|(R2>0.25&MAF>0.005)]
vcff[(genotyped)]


#transform as bed
TransToPlink('outputs/09-SEAAD_genotype/imputed/chrALL.dose.filtered.vcf.gz')



