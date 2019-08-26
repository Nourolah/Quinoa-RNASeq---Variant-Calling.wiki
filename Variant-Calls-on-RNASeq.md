## 1. Add read groups and sort 

First, it's needed to get the header of each RNASeq raw reads.

```
for i in `ls *_R1*.gz`

do

 BASE=$(basename $i | sed 's/_R1_001.fastq.gz*//g')
 echo "BASE $BASE"
 zcat $i | head -n1 | cut -f 1 -d ' ' > $BASE.header

done
```

**After installing `picard` and `gatk` from Anaconda, follow the codes below:**

```
module load anaconda3
source activate picard gatk

for f in `ls /nics/c/home/nsoltan1/nsoltan1/bam_files/*.bam`
do

 e=$( basename $f | cut -d '.' -f 1)
 l=$(head -n1 /lustre/haven/proj/UTK0091/snp/headers/${e}.header | cut -f 1 -d ' ')
 echo "f $f"
 echo "e $e"

  picard AddOrReplaceReadGroups \
  I=$f \
  O=$f.fix \
  SO=coordinate \
  RGSM=$e \
  RGLB=$e \
  RGPL=illumina \
  RGPU=$l &

done

wait
```

## 2. Mark duplicates and create index

You can also split each cultivar on individual run rather than having all the sample in one job run.

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/1_fixed_bam/*.bam`
do

  BASE=$(basename $f | cut -d '.' -f 1)
  echo "Sample $BASE"

  picard MarkDuplicates \
  I=$f \
  O=${BASE}_DupMark.bam \
  CREATE_INDEX=true \
  VALIDATION_STRINGENCY=SILENT \
  M=${BASE}_DupMark.output &
  sleep 4

done

wait
```

**Create an index `.fai` and a dictionary `.dict` for the quinoa reference genome**
```
module load samtools
samtools index GCF_001683475.1_ASM168347v1_genomic.fna
```
In case, reference genome indexing was not successful use `IGV` to create an index.

```
picard CreateSequenceDictionary R=GCF_001683475.1_ASM168347v1_genomic.fna \
                                O=GCF_001683475.1_ASM168347v1_genomic.dict
```
## 3. Split'N'Trim with default option of reassign mapping quality

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/2_marked_duplicates/*.bam`
do

  BASE=$(basename $f | sed 's/_DupMark.bam*//g' )
  echo "Sample $f"
  echo "Sample $BASE"

  gatk SplitNCigarReads \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -I $f \
  -O ${BASE}_SpN.bam &

done

wait
```
## 4. Base Quality Recalibration (Base Recalibration, Apply Recalibration, Analyze Covariates)

**Before doing this step, you should have a `.bed` file and an index (`.fai`) for the reference genome.**

  * To convert `gff` file to sorted `bed` format by `bedops` software:
```
source activate bedops
convert2bed -i gff <GCF_001683475.1_ASM168347v1_genomic.gff> quinoa.bed
```
  * To created an index:
```
gatk IndexFeatureFile -F quinoa.bed
```
Now, let's run the code below to perform base recalibration and its downstream analyses.

```
######## Base Recalibration ########

for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/3_splitN/*.bam`
do

  BASE=$(basename $f | sed 's/_SpN.bam*//g' )
  echo "Sample $f"
  echo "Sample $BASE"

  gatk BaseRecalibrator \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -I $f \
  --known-sites /lustre/haven/proj/UTK0091/snp/analysis/quinoa.bed \
  -O ${BASE}.recal_data.table &

done

wait

######## Apply Recalibration ########

for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/3_splitN/*.bam`
do

  BASE=$(basename $f | sed 's/_SpN.bam*//g' )
  echo "Sample $f"
  echo "Sample $BASE"

  gatk ApplyBQSR \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -I $f \
  -bqsr ${BASE}.recal_data.table \
  -O ${BASE}.calib.bam &

done

wait
```
* Before analyze the covariates, the code below should be run that gives a `csv` file required for plotting the variations:

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/3_splitN/*.bam`
do

  BASE=$(basename $f | sed 's/_SpN.bam*//g' )
  echo "Sample $f"
  echo "Sample $BASE"

  gatk AnalyzeCovariates \
  -bqsr ${BASE}.recal_data.table \
  -csv ${BASE}.report.csv &

done

wait
```

* Then, get the the [BQSR.R](https://raw.githubusercontent.com/broadgsa/gatk/6ba57d05eb20101517d8888f999d6d1f564d2aeb/public/gatk-tools-public/src/main/resources/org/broadinstitute/gatk/utils/recalibration/BQSR.R) code and save it in the current path.
* Install missing `R` packages if needed
```
module load r
R
install.packages("name of the package")
```

* To get the plots for covariates run code below:

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/3_splitN/*.bam`
do

  BASE=$(basename $f | sed 's/_SpN.bam*//g' )
  echo "Sample $f"
  echo "Sample $BASE"

  Rscript /lustre/haven/proj/UTK0091/snp/analysis/4_base_recalibrated/BQSR.R \
  ${BASE}.report.csv \
  ${BASE}.recal_data.table \
  ${BASE}.plot.pdf &

done

wait
```

## 5. Haplotype Calling

SNP/Indels are called based on local re-assembly of haplotypes.

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/4_base_recalibrated/*.bam`
do

 BASE=$(basename $f | sed 's/.calib.bam*//g')
 echo "Sample $f"
 echo "Sample $BASE"

  gatk HaplotypeCaller \
  -I $f \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -ERC GVCF \
  -O ${BASE}_snp.g.vcf &

done

wait
```

## 6. Genotype GVCFs

Perform joint genotyping on one or more samples pre-called with HaplotypeCaller. After this step, a column called `FILTER` will be added to the final `vcf` file with either `PASS` or `SnpCluster` as its characters.

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/5_haplotype_variant/*.vcf`
do

 BASE=$(basename $f | sed 's/_snp.g.vcf*//g')
 echo "Sample $f"
 echo "Sample $BASE"

  gatk GenotypeGVCFs \
  -V $f \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -G StandardAnnotation \
  -new-qual \
  -O ${BASE}.g.vcf &

done

wait
```

## 7. Filter Variants
* To reduce strand bias, a FisherStrand (FS) of less than 30 is defined, which uses Fisher's Exact Test to determine bias between forward and reverse strands for the reference/alternative allele. The higher the FS, the greater the bias. 
* Also, another value called Quality Depth `(QD)` is considered in the filtering (QD < 2.0), which the records will depth of coverage less than 2 will be filtered.

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/6_genotype/*.vcf`
do

 BASE=$(basename $f | cut -d '.' -f 1)
 echo "Sample $f"
 echo "Sample $BASE"

  gatk VariantFiltration \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -V $f \
  -window 35 \
  -cluster 3 \
  -filter "FS > 30.0" \
  --filter-name "FS" \
  -filter "QD < 2.0" \
  --filter-name "QD" \
  -O ${BASE}.FilterTagged.vcf &

done

wait
```

* After filtering, the `FILTER` column will have characters below: 
   1. ONLY `PASS`
   2. ONLY `SnpCluster`
   3. ONLY `FS`
   4. ONLY `QD`
   5. `FS;SnpCluster` or `QD;SnpCluster` (very few)

So, those records that has been hard-filtered and are marked as `PASS` and `SnpCluster` should be extracted for evaluation purpose. Therefore, using the code below from `SnpSnif` software (download from anaconda) can do that.

* In order to limit the access of `snpEff.jar` to lower RAMs to allow a 36-sample to run with a for-loop code on a node 
with `128G` RAM, only `3G` RAM per sample should be considered; otherwise the error `GC limit exceeded` would be received and the job will be killed.
```
source activate snpsift

for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/7_filtered_variant/*.vcf`
do

 BASE=$(basename $f | cut -d '.' -f 1)
 echo "Sample $f"
 echo "Sample $BASE"

 java -Xmx3g -jar /nics/c/home/nsoltan1/.conda/envs/snpsift/share/snpsift-4.3.1t-1/SnpSift.jar \
 filter "(FILTER = 'PASS')|(FILTER = 'SnpCluster')" \
 ${BASE}.FilterTagged.vcf > ${BASE}.Filtered.vcf &

done

wait
```

## 8. Variants Evaluation (GATK)

* An index (`idx`) is needed for the filtered files.

```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/7_filtered_variant/*.Filtered.vcf`
do

 BASE=$(basename $f | cut -d '.' -f 1)
 echo "Sample $f"
 echo "Sample $BASE"

 gatk IndexFeatureFile -F $f &

done

wait
```

Now, let's run the evaluation programs:
```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/7_filtered_variant/*.Filtered.vcf`
do

 BASE=$(basename $f | cut -d '.' -f 1)
 echo "Sample $f"
 echo "Sample $BASE"

  gatk VariantEval \
  -R /nics/c/home/nsoltan1/UTK0091/snp/analysis/1_fixed_bam/GCF_001683475.1_ASM168347v1_genomic.fna \
  -eval $f \
  -O ${BASE}.evalGatk.csv &

done

wait
```

## 9. Functional Evaluation of Variants (snpEff) - preferred

* After `source activate snpEff`, quinoa reference genome and its annotation should manually installed into the database of the software by following [snpEff documentation](http://snpeff.sourceforge.net/SnpEff_manual.html#buildAddConfig).
* After building the quinoa reference genome, the name `cq1.0` should be used as the reference genome in `snpEff`.
* Use code below to generate a `text`, `csv`, and `html` file, which describes the SNP/Indel ratio and many more stats.
```
for f in `ls /lustre/haven/proj/UTK0091/snp/analysis/7_filtered_variant/*.Filtered.vcf`
do

 BASE=$(basename $f | cut -d '.' -f 1)
 echo "Sample $f"
 echo "Sample $BASE"

  java -Xmx3g -jar /nics/c/home/nsoltan1/.conda/envs/snpeff/share/snpeff-4.3.1t-2/snpEff.jar \
  -c /nics/c/home/nsoltan1/.conda/envs/snpeff/share/snpeff-4.3.1t-2/snpEff.config \
  -csvStats ${BASE}.snpeff.csv \
  -htmlStats ${BASE}.snpeff.html \
  cq1.0 \
  $f > ${BASE}.snpeff.vcf &

done

wait
```

* To check the combination of all the records of 36 samples, use `multiqc` in the results path of each program. Finally, you will receive an `html` file with all the file records.
```
source activate multiqc
multiqc .
```