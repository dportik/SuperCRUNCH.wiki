# Post-Alignment Tasks

+ [Overview](#O)
+ [Relabel Sequence Records](#RSR)
    + [Fasta_Relabel_Seqs.py](#FRS)
+ [Trim Sequence Alignments](#TSA)
    + [Trim_Alignments_Trimal.py](#TAT)
    + [Trim_Alignments_Custom.py](#TAC)
+ [Calculate Sequence Length Heterogeneity Statistics](#CSLH)
    + [Seq_Length_Heterogeneity.py](#SLH)
+ [Convert to Nexus and Phylip Format](#CNP)
    + [Fasta_Convert.py](#FC)
+ [Concatenate Alignments](#CA)
    + [Concatenation.py](#C)


---------------

## **Overview** <a name="O"></a>

After multiple sequence alignment, there are several tasks that can be help prepare datasets for downstream analyses. One important task involves relabeling sequences, such that sequence labels are composed of taxon labels, accession numbers, voucher codes, or some combination of the above. This allows sequences to be readily identified with a unique name, making them compatible with concatenation. Details on sequence relabeling are provided in the [Relabel Sequence Records](#RSR) section. After relabeling, alignment trimming can be performed. Multiple options are available for trimming, with details provided in the [Trim Sequence Alignments](#TSA) section. Files with relabeled sequences can be readily converted into other common formats (such as nexus and phylip), and supermatrices can be created by concatenating alignments. Details for these tasks can be found in the [Convert to Nexus and Phylip Format](#CNP) and [Concatenate Alignments](#CA) sections below.

**NEW** - Alignments can be assessed for sequence length variation. For each alignment, the sequence lengths are used to calculate the mean, minimum, maximum, standard deviation, and coefficient of variation. These metrics can be calculated from the aligned sequence lengths (start and stop position in the alignment), or from the unaligned sequence lengths (just the number of base pairs in a sequence). The aligned sequence lengths coefficient of variation (ASL-CV; Portik & Wiens, in review) is a standardized measure for comparing length variation across alignments, with higher ASL-CV values indicating greater variability in sequence lengths. More details are provided in the [Calculate Sequence Length Heterogeneity Statistics](#CSLH) section.


---------------

## Relabel Sequence Records <a name="RSR"></a>

Up to this point, the sequences used in other SuperCRUNCH steps have been labeled using modified versions of the original description line (containing an accession, taxon label, gene description, voucher code, etc.). Many downstream programs are unable to use these long labels, and so they require conversion to a simpler format. Relabeling can be performed in SuperCRUNCH using several different options. For example, sequences can be labeled using:

+ A taxon name. This option can include species (two-part) and subspecies (three-part) names. This will allow alignments to be concatenated.

+ An accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name.

+ A combination of a taxon name (species, subspecies) and an accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name.

+ A combination of a voucher code and any of the above three options. The `taxon + voucher` names could allow for concatenation (e.g., for phylogeographic studies), but the `accession + voucher` names or `voucher + taxon + accession` names will not. 

The relabeling strategy selected will depend on the type of dataset being produced. For example, a species-level supermatrix would require all sequences be labeled with a taxon name to allow for concatenation. A population-level dataset for a single species could be labeled by accession number, or by taxon + accession number. This will ensure all sequences within an alignment are given a unique name, but it will not allow them to be linked across loci. To link samples in a population-level dataset, the voucher option can be used in combination with the taxon name option. Given that there are many possible ways to relabel sequences, instructions for usage and clear examples of all options are provided in the section below.


---------------

## Fasta_Relabel_Seqs.py <a name="FRS"></a>

The `Fasta_Relabel_Seqs.py` module will relabel the sequences within fasta files based on the relabeling option chosen. Three base options are available, and are used with the `-r ` flag:

+ `-r species` - Relabel using a taxon name. This option can include species (two-part) and subspecies (three-part) names. This will allow alignments to be concatenated. Example: `Hyperolius_viridiflavus`, `Hyperolius_viridiflavus_pantherinus`.

+ `-r accession` - Relabel using an accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name. Example: `AF338336.1`.

+ `-r species_acc` - Relabel using a combination of a taxon name (species, subspecies) and an accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name. Example: `Draco_volans_AB023748.1`.

By default, only species (two-part) names are constructed for the `-r species` and `-r species_acc` options. Subspecies can be included by using the `-s ` flag. The full path to a text file containing the subspecies to include must be provided with this flag. This can be the same taxon list file used in previous steps - it can include a full list of taxa (species and subspecies). However, due to how this feature is implemented, only the subspecies names are pulled from this taxon list file. 

The `--voucherize` flag can be used to append a voucher code (if present) to the end of the name produced by any of the three base options listed above. This option is generally recommended only if you used the `--vouchered` feature in the `Filter_Seqs_and_Species.py` module. This previous step would have only allowed sequences that had voucher information to be selected. This guarantees all sequences have a voucher code. If sequences have the same voucher code, using the `--voucherize` flag with the `-r species` option for relabeling will produce a consistent name for a given sample across all loci it is found in. In other words, this feature can be used to link samples in phylogeographic datasets. This can allow for concatenation downstream, or sample cohesion in various phylogeographic analyses. Here are some examples of what the `--voucherize` feature can produce, based on a record with an accession of `GU931545.1`, taxon name of `Trachylepis aurata`, and voucher ID tag of `Voucher_ZFMK75837`:

+ `-r species` + `--voucherize`: `Trachylepis_aurata_ZFMK75837`

+ `-r accession` + `--voucherize`: `GU931545.1_ZFMK75837`

+ `-r species_acc` + `--voucherize`: `Trachylepis_aurata_GU931545.1_ZFMK75837`



More empirical examples of the relabeling options are provided below.

Regardless of the relabeling scheme selected, an output key (tab-delimited table) is generated that shows the original description line for a sequence and its relabeled name. This allows you to lookup relabeled sequences to find all the information present in the original description. This could be particularly useful if you decide to relabel sequences using accession numbers, which are devoid of all taxonomic and voucher information.

`Fasta_Relabel_Seqs.py` is designed to work with a directory of alignment files in fasta format. To be recognized, the input fasta files should be labeled as `NAME.fasta` or `NAME.fa`. The `NAME` portion should not contain any periods or spaces, but can contain underscores. 


### Basic Usage:

```
python <input directory> -o <output directory> -r <relabeling option>
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-r <choice>` or `--relabel <choice>`

> **Required**: The strategy for relabeling sequence records. Choices = *species, accession, species_acc*.

##### `-s <path-to-file>` or `--subspecies <path-to-file>`

> **Optional**: Allows subspecies names to be included in the relabeling. This flag requires a full path to a text file containing all subspecies names to cross-reference in the fasta file(s). This can be the same taxon list file used in previous steps, which likely contains a mix of species and subspecies labels.

##### `--voucherize`

> **Optional**: If a `Voucher_[ID]` entry is included in the sequence description, append the ID component to the end of the species/subspecies label (e.g., `Hyperolius_nitidulus_MVZ236473`). The `Voucher_[ID]` field is generated by the `Parse_Loci.py` module.

### Example Usage:

```
python Fasta_Relabel_Seqs.py -i bin/Relabel/Input -o bin/Relabel/Output -r species -s bin/Relabel/Taxon-list.txt
```
> Above command will relabel sequences in all the alignment files present in directory `bin/Relabel/Input` using the species option (taxon names). If one of the subspecies labels present in the `Taxon-list.txt` file is found for a given sequence, that subspecies label will be used (rather than a species label). 

```
python Fasta_Relabel_Seqs.py -i bin/Relabel/Input -o bin/Relabel/Output -r accession
```
> Above command will relabel sequences in all the alignment files present in directory `bin/Relabel/Input` using the accession option (taxon names).

```
python Fasta_Relabel_Seqs.py -i bin/Relabel/Input -o bin/Relabel/Output -r species -s bin/Relabel/Taxon-list.txt --voucherize
```
> Above command will relabel sequences in all the alignment files present in directory `bin/Relabel/Input` using the species option (taxon names). If one of the subspecies labels present in the `Taxon-list.txt` file is found for a given sequence, that subspecies label will be used (rather than a species label). For all sequences with a `Voucher_[ID]` field, the voucher code will be appended to the end of the species or subspecies label.

### Outputs:

Several outputs are created in the output directory specified. A main directory is created, and the name depends on the `-r` option used:

+ **Directory** `Relabeled-by-species` - Results from using the `-r species` option.

+ **Directory** `Relabeled-by-accession` - Results from using the `-r accession` option.

+ **Directory** `Relabeled-by-species_acc` - Results from using the `-r species_acc` option.

The reason these directories are labeled by the `-r ` option is so that you can run all three options using the same output directory - the outputs won't be overwritten.

For any of the above directories created, two subdirectories will also be created inside:

+ **Directory** `Relabeled-fasta-files` - This directory will contain all the alignment files with sequences relabeled, called `NAME_relabeled.fasta`.

+ **Directory** `Relabeling-key-files` - This directory will contain all the relabeling keys, called `NAME_label_key.txt`. This summary file contains three columns:

    + Accession - The accession number of the sequence.
    
    + Taxon - The taxon name used for relabeling - note that this could be different for a given sample when the subspecies option is included (`-s `).
    
    + Description - The original description of the sequence (minus accession number) that was used for relabeling.

Here is an example of the contents of a `NAME_label_key.txt` file:

```
Accession	Taxon	Description
AF215137.1	Brookesia peyrierasi	Brookesia peyrierasi DESCRIPTION 12s ribosomal rna gene partial sequence mitochondrial
GQ921666.1	Brookesia superciliaris	Brookesia superciliaris Voucher_ZCMV150 DESCRIPTION voucher zcmv150 12s ribosomal rna rrns gene partial sequence mitochondrial
GQ921671.1	Brookesia therezieni	Brookesia therezieni Voucher_DRV5924 DESCRIPTION voucher drv5924 12s ribosomal rna rrns gene partial sequence mitochondrial
```

### Usage Examples 

To illustrate the effect of using the various relabeling options, two datasets will be shown. The first is a species-level dataset, which is intended to be used to create a supermatrix, and the second is a vouchered population-level dataset, which is intended to be used for phylogeographic analyses. 

### Relabeling a species-level dataset

This dataset contains the following sequences in an alignment (16S):

```
>JX564853.1 Arthroleptis poecilonotus DESCRIPTION mitochondrion partial genome
---TATAAGAGGCCCAGCCTGCCCAGTGATAATTTCAACGGCCGCGGTATCCTAACCGTGCAAAGGTAGCACAATAACTTGT-TCTTTC
>EF621774.1 Cardioglossa gracilis Voucher_MCZ_A136796 DESCRIPTION voucher mcz a136796 16s ribosomal rna gene partial sequence mitochondrial
---TACAAAAGGCCTAGCCTGCCCAGTGATTATTTCAACGGCCGCGGTACCCTAACCGTGCAAAGGTAGCACAATCACTTGT-TCTTTAA
>JQ711164.1 Cardioglossa melanogaster Voucher_4628 DESCRIPTION isolate 4628 16s ribosomal rna gene partial sequence mitochondrial
---TATAAGAGGCCCCGCCTGCCCAGTGATTATTTCAACGGCCGCAGTAACCTAACCGCGCAAAGGTAGCACAATCACTTGT-TCTCTAA
>EF621776.1 Cardioglossa elegans Voucher_AMCC_117611 DESCRIPTION voucher amcc 117611 16s ribosomal rna gene partial sequence mitochondrial
----ATAAGAGGCCACGCCTGCCCAGTGATCATTTCAACGGCCACGGTACCCTAACCGCGCGAAGGTAGCACAATCACTTGT-TCTCTAA
>JX564856.1 Cardioglossa leucomystax DESCRIPTION mitochondrion partial genome
---TATAAGAGGCCCCGCCTGCCCAGTGATTATTTCAACGGCCACGGTACCCTAACCGCGCGAAGGTAGCACAATCACTTGT-TCTCTAA
```

For simplicity, the sequence descriptions are shown here without the intervening sequence data:

```
>JX564853.1 Arthroleptis poecilonotus DESCRIPTION mitochondrion partial genome

>EF621774.1 Cardioglossa gracilis Voucher_MCZ_A136796 DESCRIPTION voucher mcz a136796 16s ribosomal rna gene partial sequence mitochondrial

>JQ711164.1 Cardioglossa melanogaster Voucher_4628 DESCRIPTION isolate 4628 16s ribosomal rna gene partial sequence mitochondrial

>EF621776.1 Cardioglossa elegans Voucher_AMCC_117611 DESCRIPTION voucher amcc 117611 16s ribosomal rna gene partial sequence mitochondrial

>JX564856.1 Cardioglossa leucomystax DESCRIPTION mitochondrion partial genome
```


Three of the five sequences have voucher numbers. Here are the outcomes of each relabeling option (note - sequence data not shown for simplicity!):

---------------

##### Species-level dataset: `-r species` 

```
>Arthroleptis_poecilonotus

>Cardioglossa_gracilis

>Cardioglossa_melanogaster

>Cardioglossa_elegans

>Cardioglossa_leucomystax
```

These taxon names will be consistent across loci, and will allow these alignments to be concatenated. Because this is a species-level dataset (one sequence per taxon), there will not be any duplicate names WITHIN any given alignment. 

---------------

##### Species-level dataset: `-r accession`

```
>JX564853.1

>EF621774.1

>JQ711164.1

>EF621776.1

>JX564856.1
```

Using accession numbers guarantees there will not be any duplicate names WITHIN an alignment, but we cannot concatenate alignments labeled this way. 

---------------

##### Species-level dataset: `-r species_acc`

```
>Arthroleptis_poecilonotus_JX564853.1

>Cardioglossa_gracilis_EF621774.1

>Cardioglossa_melanogaster_JQ711164.1

>Cardioglossa_elegans_EF621776.1

>Cardioglossa_leucomystax_JX564856.1
```

Here we see the taxon name, followed by the accession number. This produces a unique name for each sequence WITHIN an alignment, but we cannot concatenate alignments labeled this way. 

---------------

##### Species-level dataset: `-r species` + `--voucherize`

```
>Arthroleptis_poecilonotus

>Cardioglossa_gracilis_MCZ_A136796

>Cardioglossa_melanogaster_4628

>Cardioglossa_elegans_AMCC_117611

>Cardioglossa_leucomystax
```
Here we see the taxon name, followed by the voucher number if it is available. We might be able to concatenate alignments labeled this way - but it requires:
1. a taxon to be missing voucher information for all sequences 
or 
2. a taxon to have the exact same voucher number for all sequences
Even one taxon with a mismatch of voucher numbers would interfere with concatenation. So, this is kind of a special case scenario.

In general, for a species-level dataset produced from GenBank there is no expectation that the sequences for each taxon come from the same sample. The `--voucherize` option in this case would prevent alignment concatenation, because sequences of the same taxon would likely be labeled differently. If concatenation is not the goal, then labeling species with voucher codes could be useful (e.g., for constructing a particular gene tree). If you are using local sequences and all samples have consistent voucher codes, then this labeling option should work great for concatenation.

---------------

##### Species-level dataset: `-r accession` + `--voucherize`

```
>JX564853.1

>EF621774.1_MCZ_A136796

>JQ711164.1_4628

>EF621776.1_AMCC_117611

>JX564856.1
```

Here we see the accession, followed by the voucher number if it is available. I'm not sure why you would want to do it this way, but it's available!

---------------

##### Species-level dataset: `-r species_acc` + `--voucherize`

```
>Arthroleptis_poecilonotus_JX564853.1

>Cardioglossa_gracilis_EF621774.1_MCZ_A136796

>Cardioglossa_melanogaster_JQ711164.1_4628

>Cardioglossa_elegans_EF621776.1_AMCC_117611

>Cardioglossa_leucomystax_JX564856.1
```

Here we see the taxon name, followed by the accession number, followed by the voucher number if it is available. I'm not sure why you would want to do it this way, but it's available!

---------------

### Relabeling a vouchered population-level dataset

This dataset contains the following sequences in an alignment (ND2):

```
>GU931545.1 Trachylepis aurata Voucher_ZFMK75837 DESCRIPTION isolate zfmk75837 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
CCTTCCTATACTAATGAATCCACTTATATATTCACTTATCATATCGAGCATTGCAATGGGAACAATTATTACAATATCAAGCTTCCACTG
>GU931546.1 Trachylepis aurata Voucher_ZFMK84085 DESCRIPTION transcaucasica isolate zfmk84085 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
CCTTCCTATACTAATGAACCCACTTATATATTCACTCATTCTGTCAAGCATTGCAACAGGAACAATTATTACAATATCAAGTTTCCACTG
>GU931601.1 Trachylepis varia Voucher_KHH003 DESCRIPTION isolate khh003 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
ATCCTTCCTATACTAATGAACCCTATTATGTCCTCCATCATCCTATCAAGCGTAGCAATTGGTACAATTATTACAATATCAAGCTATCAC
>GU931602.1 Trachylepis varia Voucher_KHH006 DESCRIPTION isolate khh006 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
ATCCTTCCTATACTAATGAACCCTATTATGTCCTCCATCATCCTATCAAGCGTAGCAATTGGTACAATTATTACAATATCAAGCTATCAC
>GU931603.1 Trachylepis varia Voucher_MCZZ23277 DESCRIPTION isolate mczz23277 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
ATCCTTCCTATACTAATGAACCCTATTATGTCCTCCATCATCCTATCAAGCGTAGCAATTGGTACAATTATTACAATATCAAGCTATCAC
```

For simplicity, the sequence descriptions are shown here without the intervening sequence data:

```
>GU931545.1 Trachylepis aurata Voucher_ZFMK75837 DESCRIPTION isolate zfmk75837 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial

>GU931546.1 Trachylepis aurata Voucher_ZFMK84085 DESCRIPTION transcaucasica isolate zfmk84085 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial

>GU931601.1 Trachylepis varia Voucher_KHH003 DESCRIPTION isolate khh003 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial

>GU931602.1 Trachylepis varia Voucher_KHH006 DESCRIPTION isolate khh006 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial

>GU931603.1 Trachylepis varia Voucher_MCZZ23277 DESCRIPTION isolate mczz23277 nadh dehydrogenase subunit 2 nd2 gene complete cds mitochondrial
```


These sequences come from a single phylogeographic study. They all have voucher IDs, and were filtered accordingly using the `Filter_Seqs_and_Species.py` module. For this project, we know each sample can be linked across loci using their unique voucher code. Here are the outcomes of each relabeling option (note - sequence data not shown for simplicity!):

---------------

##### Vouchered population-level dataset: `-r species` 

```
>Trachylepis_aurata

>Trachylepis_aurata

>Trachylepis_varia

>Trachylepis_varia

>Trachylepis_varia
```

The taxon name is written for each sequence. However, because multiple sequences come from each taxon, this will create duplicate names in the file. This is problematic for many programs (including RAxML), and makes it impossible to identify which sequence belongs to which sample within a given species.

---------------

##### Vouchered population-level dataset: `-r accession`

```
>GU931545.1

>GU931546.1

>GU931601.1

>GU931602.1

>GU931603.1
```

The accession numbers are written for each sequence. This solves the problem of duplicate names within the file, but there is no way to link samples across loci.

---------------

##### Vouchered population-level dataset: `-r species_acc`

```
>Trachylepis_aurata_GU931545.1

>Trachylepis_aurata_GU931546.1

>Trachylepis_varia_GU931601.1

>Trachylepis_varia_GU931602.1

>Trachylepis_varia_GU931603.1
```

Here we see the taxon name, followed by the accession number. This solves the problem of duplicate names within the file, but there is no way to link samples across loci.

---------------

##### Vouchered population-level dataset: `-r species` + `--voucherize`

```
>Trachylepis_aurata_ZFMK75837

>Trachylepis_aurata_ZFMK84085

>Trachylepis_varia_KHH003

>Trachylepis_varia_KHH006

>Trachylepis_varia_MCZZ23277
```

Here we see the taxon name, followed by the voucher number if it is available. This will allow identification of each unique sample, and allow the samples to be linked across loci. For a vouchered population-level dataset, this relabeling scheme will allow for alignment concatenation. 

---------------

##### Vouchered population-level dataset: `-r accession` + `--voucherize`

```
>GU931545.1_ZFMK75837

>GU931546.1_ZFMK84085

>GU931601.1_KHH003

>GU931602.1_KHH006

>GU931603.1_MCZZ23277
```
Here we see the accession number, followed by the voucher number if it is available. This won't allow concatenation, but all sequence IDs will be unique WITHIN an alignment.

---------------

##### Vouchered population-level dataset: `-r species_acc` + `--voucherize`

```
>Trachylepis_aurata_GU931545.1_ZFMK75837

>Trachylepis_aurata_GU931546.1_ZFMK84085

>Trachylepis_varia_GU931601.1_KHH003

>Trachylepis_varia_GU931602.1_KHH006

>Trachylepis_varia_GU931603.1_MCZZ23277
```
Here we see the taxon name, followed by the accession number, followed by the voucher number if it is available. This won't allow concatenation, but all sequence IDs will be unique WITHIN an alignment.

---------------

### Relabeling recommendations

Hopefully the above examples illustrate how the relabeling options work, and why you might choose one over another. In general, names within an alignment must be unique. Whether or not you want names to be consistent across loci is another topic, and depends on your goals. For a species-level dataset being used to construct a supermatrix, you will want to relabel by taxon (`-r species`). This will make the names unique within an alignment and consistent across alignments, allowing for concatenation. For a vouchered population-level dataset, you may want to relabel by taxon and voucher (`-r species` + `--voucherize`). This will also make the names unique within an alignment and consistent across alignments, allowing for concatenation or samples to be linked in other analyses. 

For other datasets, it may not be necessary or possible to link names across loci. A good example is a population-level dataset that is produced from many studies. There may be great disparity in the number of samples sequenced for different loci, and it may be that each study used a separate set of samples. In this case, it is more important that sample names be unique within alignments, as it is unlikely that any name combinations will be consistent across loci. For this type of dataset, the `-r accession` or `-r species_acc` options would work well. 

---------------

## Trim Sequence Alignments <a name="TSA"></a>

---------------

## Trim_Alignments_Trimal.py <a name="TAT"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input alignment files. File formats are auto-detected and can be include fasta, nexus, or phylip formats, but input alignment files must be labeled with one of the following extensions: `NAME.fasta`, `NAME.fa`, `NAME.nexus`, `NAME.nex`, `NAME.phylip`, or `NAME.phy`.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-f <choice>` or `--format <choice>`

> **Required**: Specify the output file format for trimmed alignment. Choices = *fasta, nexus, phylip*.

##### `-a <choice>` or `--analysis <choice>`

> **Required**: Specify the trimal method for trimming alignments. Choices = *gt, noallgaps, both, gappyout*.

##### `--gt <float>`

> **Optional**: Specify the gt (gap threshold) value for trimal - the minimum fraction of sequences without a gap. Default = 0.05.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Trim_Alignments_Custom.py <a name="TAC"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the aligned and relabeled fasta files to trim

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-a <choice>` or `--analysis <choice>`

> **Required**: Specify the method for trimming alignments. Choices = *edges_internal, edges, internal*.

##### `-f <choice>` or `--format <choice>`

> **Required**: Specify the output file format for trimmed alignment. Choices = *fasta, nexus, phylip*.

##### `-w <integer>` or `--window <integer>`

> **Optional**: Sliding window size for trimming. Default = 20.

##### `-p <float>` or `--proportion <float>`

> **Optional**: Sliding window size for trimming. Default = 0.65.

##### `-t <float>` or `--threshold <float>`

> **Optional**: The proportion of residues required across the window in proportion of taxa. Default = 0.65.

##### `-d <float>` or --max_divergence <float>`

> **Optional**: The max proportion of sequence divergence allowed between any row of the alignment and the consensus sequence. Default = 0.20.

##### `-l <integer>` or `--min_length <integer>`

> **Optional**: The minimum length of alignments to keep. Default = 100.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Calculate Sequence Length Heterogeneity Statistics <a name="CSLH"></a>

---------------

## Seq_Length_Heterogeneity.py <a name="SLH"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input alignment files (fasta or phylip format).

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-f <choice>` or `--format <choice>`

> **Required**: The file format of the INPUT alignments. Choices = *fasta, phylip*.

##### `-s <choice>` or `--seqtype <choice>`

> **Required**: Use de-aligned sequence lengths (`bases`) or aligned sequence lengths (`alns`) for calculations. Choices = *bases, alns*.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Convert to Nexus and Phylip Format <a name="CNP"></a>

---------------

## Fasta_Convert.py <a name="FC"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the fasta format alignments to convert.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Concatenate Alignments <a name="CA"></a>

---------------

## Concatenation.py <a name="C"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `--informat <choice>`

> **Required**: The file format of the INPUT alignments. Choices = *fasta, phylip*.

##### `--outformat <choice>`

> **Required**: The file format for the OUTPUT concatenated alignment. Choices = *fasta, phylip*.

##### `-s <choice>` or `--symbol <choice>`

> **Required**: A base pair symbol used to represent missing data when sequences are not available for a taxon. Choices = *dash, N, ?*.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 



-----------

Last updated: September, 2019

For SuperCRUNCH v1.2
