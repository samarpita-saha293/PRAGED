# PRAGED
__A complete guide for analysing PRAGED data on a routine basis__

Please use the latest versions of these scripts on HPC. All the scripts are stored in the  below mentioned directory:
```
/home/diag_ashwin/NGS_Databases_Tools/scripts
```

### For Running jobs on a reserved node use the command
```
sbatch --reservation=diag_ashwin job.sh
```

## WGS and WES data Preprocessing

__Please compile in order:__
1. [MissionProjectFileRename.sh](MissionProjectFileRename.sh) - The renaming script enforces filename conventions according to PRAGED standards.
2. [MissionProjectFileTransfer.sh](MissionProjectFileTransfer.sh) - This script moves files into Mission project directories and separates PRAGED data from unrelated files.
3. [exomescript.sh](exomescript.sh)/[genomescript.sh](genomescript.sh) - Performs WES and WGS data analysis

__In place of exome_script you may use the following scripts as per your requirement:__

- [genomescript_withadapterseq.sh](genomescript_withadapterseq.sh) -
- [genomescript_withouttrimgalore.sh](genomescript_withouttrimgalore.sh) -
- [MissionExomeBatchRun.sh](MissionExomeBatchRun.sh) -
- [MissionExomeBatchRunwithadapterseq.sh](MissionExomeBatchRunwithadapterseq.sh) -
- [MissionExomeBatchRun_withouttrimgalore.sh](MissionExomeBatchRun_withouttrimgalore.sh) -

## Data upload to AWS

4. [awstransfer.sh](awstransfer.sh) - Transferring processed WES and WGS data

__The files uploaded for each sample are:__

- *.fastq.gz
- *recal.bam
- *recal.bai
- *.vcf
- *.tsv (Annotation files from Annovar)

## Data upload to Franklin


5. [aws-franklin.sh](aws-franklin.sh) - Uploads Fastq and vcf files to Franklin.

## Data Transfer to IBDC

6. [IBDC-filetransfer.sh](IBDC-filetransfer.sh) - Copies all samples to the current batch and generates MD5 checksums for the copied files.

```
sbatch IBDC-filetransfer.sh input.sh
```
7. [IBDC-excelfiling.sh](IBDC-excelfiling.sh) - Generates an md5sum.txt file containing the MD5 checksums of all fastq.gz files listed in input.txt.
8.  

