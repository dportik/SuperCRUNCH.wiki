**Currently in revision for v1.2, check back soon!**

# Similarity Searches and Filtering

+ [Overview](#O)
+ [Filtering 'Simple' Sequence Records](#FSSR)
    + [Cluster_Blast_Extract.py](#CBE)
+ [Filtering 'Complex' Sequence Records](#FCSR)
    + [Reference_Blast_Extract.py](#RBE)
+ [Identifying 'Contaminated' Sequences](#ICS)
    + [Contamination_Filter.py](#CF)

---------------

## **Overview** <a name="O"></a>

There are two main methods in SuperCRUNCH that can be used to filter sequences by similarity in the locus-specific fasta files. The use of each method depends on the type of sequence records you are working with, which can be broadly classified as *'simple'* or *'complex'* records. The *'simple'* records generally contain a single gene region, with minor length variation. This can be due to the fact that the same primers or probes were used to generate the sequences. In contrast, the *'complex'* records generally contain multiple gene regions (e.g., long mtDNA fragments or whole mitogenomes) and high sequence length heterogeneity. These records often contain a portion of the target region, but can also contain plenty of non-target sequence. Both of the similarity filtering methods rely on using BLASTn to perform searches, which are used to extract homologous sequences and remove non-target sequences. For more information on how the similarity filtering works, please see the relevant sections below.

In addition to filtering by similarity, an optional filter is available to identify and remove 'contaminated' sequences. This step requires a user-supplied set of sequences that represent the source of 'contamination'. For example, amphibian mtDNA sequences can be screened against human mtDNA sequences to make sure they are actually amphibian. Any set of reference sequences can be used, and the context depends on what the contamination source is expected to be. For more details on this step, please see the relevant section below.

After filtering is complete, the resulting fasta files can then be used for the Sequence Selection stage. 

---------------

## Filtering *'Simple'* Sequence Records <a name="FSSR"></a>

The *'simple'* sequence records generally contain a single gene region, with minor length variation. Similarity searches are performed using BLASTn, which requires a set of reference sequences. Because of the nature of *'simple'* records (one gene, minor length variation), the reference sequences can be selected automatically from the set of records for a given gene. This is accomplished by initially clustering the sequences by similarity, and then designating the largest cluster as the reference sequence set. All starting sequences (including those in the reference set) are then BLASTed to the reference sequences (excluding self-hits) to identify homologous regions. If necessary, sequences are trimmed to remove any non-target sequence from the record. Likewise, any records that fail to produce significant BLAST scores are simply discarded. This is all performed using the `Cluster_Blast_Extract.py` module.

The automatic selection of reference sequences in `Cluster_Blast_Extract.py` is an important feature, as it allows thousands of loci to be filtered with limited guidance. For example, it can be used to filter sequence capture data (including UCEs), in which specific regions have been targeted for each locus. This approach also works well for traditional Sanger sequenced loci, such as commonly used nuclear genes. It is important to highlight that the success of `Cluster_Blast_Extract.py` relies on a majority of the sequence records being *'simple'* records (same gene region, minor length variation). If a majority of the records are *'complex'*, or a particular locus has a strong mix of *'simple'* and *'complex'* records, you should not use this method - see the [Filtering *'Complex'* Sequence Records](#FCSR) section instead.

---------------

## Cluster_Blast_Extract.py <a name="CBE"></a>


### Basic Usage:

```
python Cluster_Blast_Extract.py -i <fasta file directory> -o <output directory> -b <blast algorithm> -m <blast coordinate strategy>
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory containing the parsed locus-specific fasta files. Fasta files in the directory must have the extension '.fa' or '.fasta' to be read.

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-b <choice>`

> **Required**: The BLAST algorithm to use. Choices = *blastn, blastn-short, dc-megablast, megablast*. Recommended for most datasets: dc-megablast.

##### `-m <choice>`

> **Optional**: The strategy for dealing with multiple non-overlapping blast coordinates. Choices = *span, nospan, all*. Default = span.

##### `--max_hits <integer>`

> **Optional**: The maximum number of blast matches allowed per input sequence. May want to set < 300 for large sequence sets. If omitted, no limit is set.

##### `--bp_bridge <integer>`

> **Optional**: The base pair distance used to merge non-overlapping blast coordinates for `-m span` choice. Default = 100.

##### `--threads <integer>`

> **Optional**: Specifies number of threads to use for BLASTn. Default = 1. Recommended: 4.

### Example Usage:

```
python Cluster_Blast_Extract.py -i bin/cluster-blast/input/ -o bin/cluster-blast/output/ -b dc-megablast -m span --max_hits 300
```
> Above command will perform automated clustering, BLASTing using *dc-megablast* (with hit limit imposed), and the *span* strategy for BLAST coordinates for each unaligned fasta file present in the `cluster-blast/` input directory.

### Outputs:

Several outputs are created in the output directory specified. 

+ Directory `/Clustering-Output-Files` - For each locus, this directory contains the output files from cd-hit-est (ex., `LOCUS_Out.clstr`), which delimit the sequence clusters. There will also be a corresponding fasta file composed of the largest sequence cluster, labeled as `LOCUS_clusterDB.fasta`.

+ Directory `/Blast-Output-Files` - For each locus, this directory contains the BLASTn results in output format 6. The files are labeled as `LOCUS_blast_results.txt`. 

+ Directory `/Blast-Trimming-Log-Files` - For each locus, this directory contains a summary file of the sequence length used for each record, including the starting length, trimmed length, and coordinates used. These files are labeled `Log_File_LOCUS.txt`. If any sequences failed to produce significant hits, those were discarded. For each locus, if there were any discarded sequences, they are written to a fasta file called `Log_BadSeqs_LOCUS.fasta`. These files can be inspected to ensure the discarded sequences are indeed non-target.

+ Directory `/Filtered-Fasta-Files` - For each locus, this directory contains a fasta file with the trimmed sequences that passed similarity filtering. These files should be used for the next step - sequence selection.

+ File `Filtered_Fasta_File_List.txt` - This file is a list of the fasta file names present in the `/Filtered-Fasta-Files` output directory. That is, these are the loci for which some number of sequences passed the filtering step.


---------------

## Filtering *'Complex'* Sequence Records <a name="FCSR"></a>

The *'complex'* records generally contain multiple gene regions (e.g., long mtDNA fragments or whole mitogenomes) and high sequence length heterogeneity. These records will contain the target region, but also plenty of non-target sequence. Similarity searches are performed using BLASTn, which requires a set of reference sequences. Because of the nature of *'complex'* records, selecting references automatically from the set of starting sequences is unreliable. Instead, the best approach is to provide high quality reference sequences for the target region for the gene of interest. All starting sequences are then BLASTed to the reference sequences (excluding self-hits, if present) to identify homologous regions. If necessary, sequences are trimmed to remove any non-target sequence from the record. Likewise, any records that fail to produce significant BLAST scores are simply discarded. This is all performed using the `Reference_Blast_Extract.py` module. 

The `Reference_Blast_Extract.py` module requires more input than the `Cluster_Blast_Extract.py` module, as reference sequences must be supplied by the user. However, this offers extremely fine-control over the filtering stage and outcome. For example, by supplying a reference sequence set for a particular mtDNA gene, that *exact* target region can be extracted from a set of records which include partial sequences for that gene, long mtDNA fragments, and entire mitogenomes. There are also several reference sequence sets available in the Data folder [here](https://github.com/dportik/SuperCRUNCH/tree/master/data/reference-sequence-sets). Many of these were created by extracting the annotated regions of the mitogenomes using Geneious, and a similar approach can be taken for your organism of interest.


---------------

## Reference_Blast_Extract.py <a name="RBE"></a>


### Basic Usage:

**For filtering a single locus:**
```
python Reference_Blast_Extract.py -i <input directory> -o <output directory> -d <reference fasta name> -e <empirical fasta name> -b <blast algorithm> -m <blast coordinate strategy>
```

**For filtering multiple loci:**
```
python Reference_Blast_Extract.py -i <input directory> -o <output directory> --multisearch <path to map file> -b <blast algorithm> -m <blast coordinate strategy>
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory containing the reference(s) and the empirical fasta file(s).

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-e <filename>`

> **Required for OPTION 1**: The name of an empirical fasta to blast to the database. Provide file name only, rather than full path. This file should be located in the input directory (-i), and it will identified using only the file name. **DO NOT PROVIDE A FULL FILE PATH**. 

##### `-d <filename>`

> **Required for OPTION 1**: The name of the reference fasta file that will be used to create the blast database. Provide file name only, rather than full path. This file should be located in the input directory (-i), and it will identified using only the file name. **DO NOT PROVIDE A FULL FILE PATH**. 

##### `--multisearch <path-to-file>`

> **Required for OPTION 2**: If multiple empirical fasta + blast database pairs are present in the -i (input) directory, provide the full path to a tab-delimited text file containing the pair information to allow all of them to run sequentially.

##### `-b <choice>`

> **Required**: The BLAST algorithm to use. Choices = *blastn, blastn-short, dc-megablast, megablast*. Recommended for most datasets: dc-megablast.

##### `-m <choice>`

> **Optional**: The strategy for dealing with multiple non-overlapping blast coordinates. Choices = *span, nospan, all*. Default = span.

##### `--max_hits <integer>`

> **Optional**: The maximum number of blast matches allowed per input sequence. May want to set < 300 for large sequence sets. If omitted, no limit is set.

##### `--bp_bridge <integer>`

> **Optional**: The base pair distance used to merge non-overlapping blast coordinates for `-m span` choice. Default = 100.

##### `--threads <integer>`

> **Optional**: Specifies number of threads to use for BLASTn. Default = 1. Recommended: 4.

### Example Usage:

```
python Reference_Blast_Extract.py -i bin/Ref-Blast/Input -o bin/Ref-Blast/Output-d ND2_references.fasta -e ND2.fasta -b dc-megablast -m span --max_hits 300 --threads 4
```
> Above command will form a BLAST database from `ND2_references.fasta` and BLAST sequences from `ND2.fasta` to the database using the *dc-megablast* algorithm with 4 threads, the *span* strategy for BLAST coordinate merging, and a hit limit of 300. The outputs are  written to the `bin/Ref-Blast/Output` directory.


### Outputs:

Several outputs are created in the output directory specified. 

+ Directory `/Blast-Output-Files` - For each locus, this directory contains the BLASTn results in output format 6. The files are labeled as `LOCUS_blast_results.txt`. 

+ Directory `/Blast-Trimming-Log-Files` - For each locus, this directory contains a summary file of the sequence length used for each record, including the starting length, trimmed length, and coordinates used. These files are labeled `Log_File_LOCUS.txt`. If any sequences failed to produce significant hits, those were discarded. For each locus, if there were any discarded sequences, they are written to a fasta file called `Log_BadSeqs_LOCUS.fasta`. These files can be inspected to ensure the discarded sequences are indeed non-target.

+ Directory `/Filtered-Fasta-Files` - For each locus, this directory contains a fasta file with the trimmed sequences that passed similarity filtering. These files should be used for the next step - sequence selection.

---------------

## Identifying 'Contaminated' Sequences <a name="ICS"></a>

---------------

### Basic Usage:

**For filtering a single locus:**
```
python Contamination_Filter.py -i <input directory> -o <output directory> -d <contamination fasta name> -e <empirical fasta name> -b <blast algorithm>
```

**For filtering multiple loci:**
```
python Contamination_Filter.py -i <input directory> -o <output directory> --multisearch <path to map file> -b <blast algorithm> 
```


## Contamination_Filter.py <a name="CF"></a>

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory containing the reference(s) and the empirical fasta file(s).

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-e <filename>`

> **Required for OPTION 1**: The name of an empirical fasta to blast to the database. Provide file name only, rather than full path. This file should be located in the input directory (-i), and it will identified using only the file name. **DO NOT PROVIDE A FULL FILE PATH**. 

##### `-d <filename>`

> **Required for OPTION 1**: The name of the reference fasta file that will be used to create the blast database. Provide file name only, rather than full path. This file should be located in the input directory (-i), and it will identified using only the file name. **DO NOT PROVIDE A FULL FILE PATH**. 

##### `--multisearch <path-to-file>`

> **Required for OPTION 2**: If multiple empirical fasta + blast database pairs are present in the -i (input) directory, provide the full path to a tab-delimited text file containing the pair information to allow all of them to run sequentially.

##### `-b <choice>`

> **Required**: The BLAST algorithm to use. Choices = *blastn, blastn-short, dc-megablast, megablast*. Recommended for most datasets: dc-megablast.

##### `--max_hits <integer>`

> **Optional**: The maximum number of blast matches allowed per input sequence. May want to set < 300 for large sequence sets. If omitted, no limit is set.

### Example Usage:

```
python Contamination_Filter.py -i bin/contamfilter/ND2/Input -o bin/contamfilter/ND2/Output -d Human_ND2.fasta -e ND2.fasta -b megablast
```

> Above command will form a BLAST database from `Human_ND2.fasta` and BLAST sequences from `ND2.fasta` to the database using the *megablast* algorithm. Both files are in the `bin/Ref-Blast/` directory, where output files are also written.


### Outputs:

Several outputs are created in the output directory specified. 

+ Directory `/Blast-Output-Files` - For each locus, this directory contains the BLASTn results in output format 6. The files are labeled as `LOCUS_blast_results.txt`. An additional file will be present called `LOCUS_extracted_Contaminated_Seq_Summary.txt`, which contains a summary of the number of sequences passing the filter, and those failing the filter (including the sequence names/descriptions).

+ Directory `/Contaminated-Sequences` - If any sequences failed the contamination filter and were discarded, they will be here. For each locus, if there were any discarded sequences, they are written to a fasta file called `LOCUS_extracted_contaminated.fasta`. These files can be inspected to ensure the discarded sequences are indeed non-target.

+ Directory `/Filtered-Fasta-Files` - For each locus, this directory contains a fasta file with the trimmed sequences that passed similarity filtering. These files should be used for the next step - sequence selection.

-----------

Last updated: September, 2019

For SuperCRUNCH v1.2
