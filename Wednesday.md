<!-- TOC depthFrom:1 depthTo:6 withLinks:1 updateOnSave:1 orderedList:1 -->

1. [Quality control and pre-processing](#quality-control-and-pre-processing)
2. [Getting ready](#getting-ready)
3. [Gathering the data](#gathering-the-data)
4. [First look at the australian OSD samples](#first-look-at-the-australian-osd-samples)
5. [Clipping Illumina adapters](#clipping-illumina-adapters)
6. [Merging reads](#merging-reads)
7. [Quality trimming and assessing error rates](#quality-trimming-and-assessing-error-rates)

<!-- /TOC -->

* * *

# Quality control and pre-processing

This will be a primer of raw amplicon pre-processing. There are many different ways to process the raw amplicon data and basically it depends on what analyses are you planning to do. We will be using:

-   [FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/): A quality control tool for high throughput sequence data.
-   [MultiQC](http://multiqc.info/): Aggregate results from bioinformatics analyses across many samples into a single report
-   [Vsearch](https://github.com/torognes/vsearch): Versatile open-source tool for metagenomics (An open source alternative to USEARCH)
-   [BBduk](https://sourceforge.net/projects/bbmap/): Introducing BBDuk: Adapter/Quality Trimming and Filtering

# Getting ready

First we will need to install some tools. For this we will use [bioconda](<>). Bioconda is a very convenient way of managing software when you don't have administration rights or you don't want to deal with complex installation in Linux systems.

First we will create a folder in our home and we will move there:

```bash
mkdir ~/thursday
cd ~/thursday
```

Now let's downloand miniconda from it's website. Now that are command line ninjas we can do it this way:

```bash
wget https://repo.continuum.io/miniconda/Miniconda3-latest-Linux-x86_64.sh
```

On Monday you should be introduced to Linux permissions, let's make the file we downloaded executable:

```bash
chmod +x Miniconda3-latest-Linux-x86_64.sh
```

And let's execute the installer:

```bash
./Miniconda3-latest-Linux-x86_64.sh
```

Follow the instructions and say **yes** to all questions. Once it's done let's source our _~/.bashrc_ so we will be able to use the new installation:

```bash
source ~/.bashrc
```

Conda has several channels, where you can install different softwares. We will add the following channels:

```bash
conda config --add channels defaults
conda config --add channels conda-forge
conda config --add channels bioconda
```

Now we have the [**bioconda**](http://bioconda.github.io/) one ready to install more than 2700 bioinformatic packages!

Now we will create a virtual environment with all the tools we need for pre-processing:

```bash
conda create -n preproc vsearch bbmap fastqc multiqc
```

It will install a lot of different packages, be patient. You can start to read the next steps :-)

Once is done we will activate the virtual environment and all the tools we need will be available:

```bash
source activate preproc
```

# Gathering the data

To get the data used in this tutorial you can download the data from [here](https://github.com/genomewalker/p2p) or clone the repository with git:

```bash
git clone https://github.com/genomewalker/p2p.git
```

There are two main folders Wednesday and Friday... In Wednesday:

-   **data**: data used in the tutorials
    -   fastq: original reads after demultiplexing
    -   fastq_ac: reads after clipping the adapters
    -   fastq_merged: sequences after the read merging
    -   fastq_merged_bad: sequences after the read merging without restrictions
    -   fastq_qual_filt: sequences after filtering by the maximum number expected of errors
    -   fastq_qual_trim: sequences after trimming by Qscores
    -   fastq_qual_trim_filt: sequences after trimming by Qscores and filtering by the maximum number expected of errors
    -   fastqc_output: fastqc and multiqc output
    -   resources: Illumina adapters for bbduk.sh
-   **figures**: Plots created for the tutorial

> Also a basic knowledge of command line ([BASH](https://www.gnu.org/software/bash/manual/html_node/)) is needed, we will use [for loops](https://www.gnu.org/software/bash/manual/html_node/Looping-Constructs.html#Looping-Constructs) and [parameter expansion](https://www.gnu.org/software/bash/manual/html_node/Shell-Parameter-Expansion.html)

We will create an extra folder with the name **results** where we will do the tutorial:

```bash
cd p2p/wednesday/
mkdir results
cd results
```

# First look at the australian OSD samples

The raw data is a compressed **FASTQ** file. Details about the FASTQ format can be found in the [original publication](http://nar.oxfordjournals.org/content/38/6/1767) or check [wikipedia](https://en.wikipedia.org/wiki/FASTQ_format) for a quick description. Below you can find an example of a single read in FASTQ format:

```text
@HWI-M02024:109:000000000-ABR79:1:1101:18881:2628 1:N:0:CCTTGAAA
GTGTTGTCGAAGGCGACCAGGGGCGCACCTTTCTCGACCGCCGCGCCGTCTTCGGCCAGCCATTGCACCGACAGGTTCCACTCGTCGGTCTTGGGCACAGAGAACTCGGTCGAGACGAGCGTGTCGACTTCCCCGGTCAAGAACAGGTGCTGCTCCAAAGCGCCGTGCGTGACGGCGATGACGTCCCGCTTGGCGTCGGGGGATTGCAGCGGCGAGCACCCTGCCAGCGCCAGCAGCACCGACGCCCAGGCAACGCGCCGGCTAGGACTCCGCATGATGCTCCTGCGCGTCAGGGGCCCT
+
CCCCCGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG5EGGGGGGGGGGDEGGF>EGGGGGGGGGGGGGGGGGGDGGGGGGGGGGGGGGGEGGGGGG6EDEGGGGGGGCFFGFGDDDGGGGG3C<FGG<FGDGDFFFFFF=F?@?FBFB@EEF?>BF>DF
```

For Illumina derived reads we can find differences depending of the [CASAVA](https://support.illumina.com/sequencing/sequencing_software/casava.html) version used (the CASAVA software has been recently discontinued by Illumina). Those differences are based in how the quality values are reported, the so called [PHRED quality scores](https://en.wikipedia.org/wiki/Phred_quality_score). Phred quality scores represent the estimated probability of an error. Phred scores are integer values (0 to 41) encoded using [ASCII](https://en.wikipedia.org/wiki/ASCII) characters. Depending on the technology and the base caller used, it could be encoded using ASCII 33 or ASCII 64 (that means which ASCII character is used as start point for the encoding, in case of phred33, the ASCII character 33 is **!** and for phred64, the ASCII character 64 is **@**).

In the case of the OSD reads, CASAVA version is 1.8+, and are encoded using phred33.
[Here](http://gatkforums.broadinstitute.org/discussion/4260/how-should-i-interpret-phred-scaled-quality-scores) you can find a nice explanation of the rationale behind the quality scores. High-throughput sequencing can present different pathologies, a nice read is this [paper](http://onlinelibrary.wiley.com/doi/10.1111/mec.12680/abstract) where several of this pathologies are described.

To have an idea of how our raw reads look, we will use FASTQC to inspect the quality of the reads in the command line:

```bash
mkdir fastqc_paired
fastqc ../data/fastq/*.fastq.gz -o fastqc_paired
```

FASTQC will generate a [**bunch of files**](https://github.com/genomewalker/p2p/tree/master/data/fastqc_output/fastqc_paired) and an HTML report. Usually one has to check manually each of the generated files. Fortunately, multiQC can scan a folder with the FASTQC outputs and generate a combined report.

```bash
multiqc fastqc_paired -o multiqc_paired
```

We will get an HTML report with all read files combined. Results can be found [here](https://github.com/genomewalker/p2p/tree/master/wednesday/data/fastqc_output/multiqc_paired). Examples of the plots in the multiqc report are:

**Read quality histogram**
![Quality histogram](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_paired_qual_hist.png)

**Read length distribution**
![Read length distribution](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_paired_len_dist.png)

**Adapter content**
![Adapter content](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_paired_adap_cont.png)

Have a look at the report. Can you spot problems on the raw reads? In case the sequences present problems, can you think on how we can solve them?

# Clipping Illumina adapters

Illumina libraries (we will only describe TruSeq used for the OSD) are constructed by ligating adapters that will bind to the flowcell to short fragments of DNA. [Here](http://tucf-genomics.tufts.edu/documents/protocols/TUCF_Understanding_Illumina_TruSeq_Adapters.pdf) and [here](http://nextgen.mgh.harvard.edu/IlluminaChemistry.html) you can find a more detailed description of the Illumina chemistry.

As you have observed in the multiqc report, we almost don't have traces of the Illumina adapters because they have been removed by the sequencing center. But usually this is not the case and the presence of the adapters will be a problem during the downstream analyses or when we will need to prepare for the submission of the reads to ENA or NCBI SRA where technical sequences must be removed before submission.

To remove those adapters there are plenty of programs that perform this task like Trimmomatic, Cutadapt, Sickle, BBTools and many others. For this tutorial we will use bbduk from BBTools. It is implemented in Java and therefore architecture independent (can run on Windows, Linux or Mac OS X). It fast and very accurate in clipping adapters. First we will create a folder to store the results:

```bash
mkdir fastq_ac
cd fastq_ac
```

and then we will use a **for loop** to iterate over al _fastq_ files and clip the adapters:

```bash
for file in ../../data/fastq/*R1.fastq.gz; do
    fname=$(basename "${file}")
    bbduk.sh -Xmx1g in1="${file}" in2="${file/R1/R2}" out1="${fname/R1.fastq.gz/R1.ac.fastq.gz}" out2="${fname/R1.fastq.gz/R2.ac.fastq.gz}" ref=../../data/resources/adapters.fa tbo tpe k=23 mink=11 hdist=1 ktrim=r
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
BBDuk version 35.85
maskMiddle was disabled because useShortKmers=true
Initial:
Memory: max=1029m, free=999m, used=30m

Added 45266 kmers; time: 	0.227 seconds.
Memory: max=1029m, free=950m, used=79m

Input is being processed as paired
Started output streams:	0.205 seconds.
Processing time:   		2.000 seconds.

Input:                  	62086 reads 		15573025 bases.
KTrimmed:               	8 reads (0.01%) 	537 bases (0.00%)
Trimmed by overlap:     	44 reads (0.07%) 	459 bases (0.00%)
Result:                 	62086 reads (100.00%) 	15572029 bases (99.99%)

Time:   			2.486 seconds.
Reads Processed:       62086 	24.97k reads/sec
Bases Processed:      15573k 	6.26m bases/sec
```

BBtools already contains a file with a collection of adapters in fasta format, in our case we use the common Illumina adapters found in the file data/resources/adapters.fa. In case you are using different adapters you should add them to the file. The different parameters used with bbduk are **ref** for the adpater file, **ktrim=r** specifies right-trimming (3'-adapters), **k=23** the k-mer size to use, **kmin=11** minimum k-mer size, **hdist=1** allow one mismatch, **tbo** to trim adapters based on pair overlap detection and **tpe** to trim both reads to the same length. For more detailed information you can execute **bbduk.sh** without any parameter.

We can check the effect of the adapter clipping with FASTQC on the new files created in the folded fastq_ac. If we run fastqc and multiqc:

```bash
mkdir fastqc_ac
fastqc fastq_ac/* -o fastqc_ac
multiqc fastqc_ac/ -o multiqc_ac
```

In our example there is not so much difference because the Illumina adapters where already removed by the sequencing center.

# Merging reads

If you have paired-end reads they can be merged if overlapping region exist. Merging reads will result in a longer read that can be useful for different downstream analyses like OTU picking and taxonomic classification, reducing the number of errors or simply reducing the size of the dataset.

There are many different programs for read merging, some of them are FLASH, PANDASeq, COPE, SeqPrep, PEAR, BBmerge, vsearch... We will use vsearch that implements the PEAR algorithm for the read merging. But not all programs perform equally, have a look to [this comparison](https://colab.mpi-bremen.de/wiki/display/microb3/OSD+LGC+TestRun+Sept+2014+merging+comparison) between different merging programs and their effect in the SILVAngs results.

Illumina reads usually have a quality degradation towards the 3' end, this implies that to merge the read pairs a certain amount of overlapping should exist. In our case we are using the primer combination 515F-806R that will produce a fragment of 291nt. To merge the reads and reduce the number of sequencing errors we should be quite strict and define a large overlapping region. Usually is recommended to have at least a 50% of overlap.

In the command line:

```bash
mkdir fastq_merged
cd fastq_merged

for file in ../fastq_ac/*R1.ac.fastq.gz; do
  fname=$(basename "${file}")
  vsearch --threads 2 --fastq_maxmergelen 291 --fastq_minovlen 125 --fastq_mergepairs "${file}" --reverse "${file/R1/R2}" --fastq_ascii 33 --fastqout "${fname/R1.ac.fastq.gz/merged.ac.fastq}" --fastq_allowmergestagger
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
vsearch v2.3.0_osx_x86_64, 16.0GB RAM, 4 cores
https://github.com/torognes/vsearch

Merging reads 100%
     31043  Pairs
     26328  Merged (84.8%)
      4715  Not merged (15.2%)
```

We defined the arguments **--fastq_minovlen**, **--fastq_maxmerlen** to control our merging overlap and maximum length of the merged fragment. We also used **--fastq_allowmergestagger**, although not ncessary for our case it can be useful when our fragments are shorter than read length and the read tail of forward sequence possibly exceeds read head of reverse sequence or read tail of reverse sequence possibly exceeds read head of forward sequence.

Let's have a look to the fastqc results:

```bash
mkdir fastqc_merged
fastqc fastq_merged/* -o fastqc_merged/
multiqc fastqc_merged/ -o multiqc_merged/
```

**Sequence quality histogram**
![Quality histogram](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_merged_qual_hist.png)

**Sequence length distribution**
![Length distribution](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_merged_len_dist.png)

We see that the quality has increased (capped to Q41) in the region where the overlap exists and the peak of the length distribution is around 250nt.

Just as an experiment we will run vsearch without specifying any restrictions:

```bash
mkdir fastq_merged_bad
cd fastq_merged_bad
for file in ../fastq_ac/*R1.ac.fastq.gz; do
    fname=$(basename "${file}"); vsearch --threads 2 --fastq_mergepairs "${file}" --reverse "${file/R1/R2}" --fastq_ascii 33 --fastqout "${fname/R1.ac.fastq.gz/merged.ac.fastq}" --fastq_allowmergestagger
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
vsearch v2.3.0_osx_x86_64, 16.0GB RAM, 4 cores
https://github.com/torognes/vsearch

Merging reads 100%
     31043  Pairs
     28748  Merged (92.6%)
      2295  Not merged (7.4%)
```

As we can see, we got more reads merged but if we look to the results from FASTQC we will see that we have longer sequences and the quality values are broken at the aproximate position of 250nt

```bash
mkdir fastqc_merged_bad
fastqc fastq_merged_bad/* -o fastqc_merged_bad/
multiqc fastqc_merged_bad/ -o multiqc_merged_bad/
```

**Sequence quality histogram**
![Quality histogram](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_merged_bad_qual_hist.png)

**Sequence length distribution**
![Length distribution](https://raw.githubusercontent.com/genomewalker/p2p/master/wednesday/figures/mutiqc_merged_bad_len_dist.png)

# Quality trimming and assessing error rates

After the reads have been merged, we should explore the quality of our reads and filter/trim the low quality ones. In an ideal world we should have included a mock community in our experimental design and co-sequence it with our samples. The mock community will help us to explore the relationships between the Q-scores and the true error rate and we will be able to fine-tune the quality filtering process. We have three main ways to improve/discard the quality of our sequences:

-   Using Mock communities and the mothur command [seq.errors](http://www.mothur.org/wiki/MiSeq_SOP#Reducing_sequencing_and_PCR_errors)

-   Quality trimming based on the PHRED quality scores. For example, using a threshold of a Q-score of 20 will provide high quality reads. There are many programs that can trim sequences based on the Q-scores, but not all of them do it properly (short explanation [here](http://www.drive5.com/usearch/manual/readqualfiltering.html)) BBduk is one of them. It uses the phred algorithm (Mott) to trim the sequences, [here](http://www.phrap.org/phredphrap/phred.html) you can find a detailed explanation of the algorithm.

-   Calculate the error-probability distribution of a sequence based on its Q-scores. There are two recent papers describing this approach.
-   [Edgar & Flyvbjerg, 2015](http://bioinformatics.oxfordjournals.org/content/31/21/3476) where the expected errors of a sequence can be calculated from a Poisson distribution as the sum of the error probabilities of each base
-   [Puente-Sánchez et al., 2016](http://nar.oxfordjournals.org/content/44/4/e40.short) where they implemet a Poisson binomial filtering (PBF) method, which is able to determine the error-probability distribution of any sequence with associated quality scores

Here I will show the quality trimming using BBduk and the expected errors estimation based on Edgar & Flyvbjerg (2015) implemented in vsearch and explained [here](http://www.drive5.com/usearch/manual/exp_errs.html).

Let's trim the merged sequences using BBduk:

```bash
mkdir fastq_qual_trim
cd fastq_qual_trim
for file in ../fastq_merged/*merged.ac.fastq; do
     fname=$(basename "${file}")
     bbduk.sh in="${file}" out="${fname/ac/qc}.gz" trimq=20 qtrim=rl minlen=100 maxns=0
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
BBDuk version 35.85
Initial:
Memory: max=1407m, free=1369m, used=38m

Input is being processed as unpaired
Started output streams:	0.184 seconds.
Processing time:   		0.332 seconds.

Input:                  	26328 reads 		6662490 bases.
QTrimmed:               	3063 reads (11.63%) 	25288 bases (0.38%)
Low quality discards:   	0 reads (0.00%) 	0 bases (0.00%)
Result:                 	26327 reads (100.00%) 	6637202 bases (99.62%)

Time:   			0.555 seconds.
Reads Processed:       26328 	47.40k reads/sec
Bases Processed:       6662k 	11.99m bases/sec
```

The different parameters used by bbmerge.sh are **trimq=20** to trim to a quality of 20 with the phred algorithm, **qtrim=rl** to trim left and right sides, **minlen=100** to discard reads shorter than 100nt and **maxns=0** to remove reads with ambiguous bases.

How many reads are discarded? Check the resulting reads with FASTQC, do we see any improvement?

Then we will use vsearch to filter sequences based on the expected numbers of errors. We will be really strict and we will set the maximum number expected of errors (E_max) to 0.25 (The smaller the value the more quality the read will have)

```bash
mkdir fastq_qual_filt
cd fastq_qual_filt
for file in ../fastq_merged/*merged.ac.fastq; do
     fname=$(basename "${file}")
     vsearch --fastq_filter "${file}" --fastq_maxns 0 --fasta_width 0 --eeout --fastqout "${fname/ac/qc.ee_25}" --fastaout "${fname/ac.fastq/qc.ee_25.fasta}" --fastq_maxee 0.25
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
vsearch v2.3.0_osx_x86_64, 16.0GB RAM, 4 cores
https://github.com/torognes/vsearch

Reading input file 100%
24433 sequences kept (of which 0 truncated), 1895 sequences discarded.
```

The different parameters used for the filtering are **--fastq_maxns 0** to remove reads with ambiguous bases; **--fasta_width 0** to avoid the wrapping of the sequence in the fasta format; **--eeout** to print the number of expected errors in the fasta header and **--fastq_maxee 0.25** to set the number of expected error threshold. As example of the output:

```text
>M01153:28:000000000-ABJE2:1:1101:13868:1924 1:N:0:0;ee=0.0691;
TACGAGGGGTGCTAGCGTTGTCCGGATTTACTGGGCGTAAAGGGTACGTAGGCGTTTTAATAAGTTGTATGTTAAATATCTTAGCTTAACTAAGAAAATGCATCCAAAACTGTTAAAATAGAGTTTGAGAGAGGAACGCAGAATTCATGGTGGAGCGGTGACATGCGTAGATATCATGAGGAAAGTCAAATGCGAAGGCAGCCTTCTGGCTCAAAACTGACGCTGAGGTACGAAAGCGTGGGGAGCGAACAGG
```

We can see that for this sequence the expected number of errors is 0.0691

In addition, we also can trim and filter by the expected number of errors:

```bash
mkdir fastq_qual_trim_filt
cd fastq_qual_trim_filt
for file in ../fastq_qual_trim/*merged.qc.fastq.gz; do
    fname=$(basename "${file}")
    vsearch --fastq_filter "${file}" --fastq_maxns 0 --fasta_width 0 --eeout --fastaout "${fname/qc.fastq.gz/qc.ee_25.fasta}" --fastqout "${fname/qc.fastq.gz/qc.ee_25.fastq}" --fastq_maxee 0.25
done
cd ..
```

This will produce the following output:

<sup>**Note: Only showing the output for OSD189_6_14_YNG**<sup>

```text
vsearch v2.3.0_osx_x86_64, 16.0GB RAM, 4 cores
https://github.com/torognes/vsearch

Reading input file 100%
25071 sequences kept (of which 0 truncated), 1256 sequences discarded.
```
