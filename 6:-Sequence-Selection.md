# Sequence Selection

+ [Overview](#O)
+ [Selecting Sequences](#SS)
    + [Filter_Seqs_and_Species.py](#FSS)
+ [Enforcing Minimum Sequence/Taxon Requirement](#MTR)
    + [Fasta_Filter_by_Min_Seqs.py](#FBMS)
+ [Creating a Table of Accession Numbers From All Loci](#CTAN)
    + [Make_Acc_Table.py](#MAT)
+ [Calculating the Possible Number of Supermatrix Combinations](#CSC)
    + [Infer_Supermatrix_Combinations.py](#ISC)
    

---------------

## **Overview** <a name="O"></a>

The sequence selection stage of SuperCRUNCH allows you to construct different types of datasets, including traditional species-level supermatrices as well as population-level datasets. There are a variety of methods for sorting and filtering sequences. These methods are perhaps most important for constructing supermatrices, where a single representative sequence often must be chosen from a pool of available sequences for each taxon for each locus. For example, the longest sequence can be selected or a random selection can be made, and a minimum length filter can be applied. Additional filters include requiring an error-free reading frame to retain a coding sequence, or only including sequences which have associated voucher information. The latter option, which only retains vouchered sequences, is particularly useful for constructing phylogeographic datasets. Extensive documentation for sequence selection is available in the [Selecting Sequences](#SS) section below.

Following the sequence selection step, there will likely be a reduction in the number of sequences in the filtered locus-specific fasta files (especially for supermatrices). At this point, there may be loci for which there simply aren't enough data to make them worth including. For a supermatrix, this translates to the number of species present for a locus, but for population-level datasets this is the actual number of retained sequences. It is easy to set a minimum threshold for the number of taxa/sequences and apply it to all loci, removing those which fall below the threshold. More details are provided in the [Enforcing Minimum Sequence/Taxon Requirement](#MTR) section below.

A major challenge of working with GenBank data is organizing the accession numbers for publication, which allows the dataset to be reproduced. This process can be performed automatically using SuperCRUNCH, which will produce a table containing all taxa and their corresponding accession numbers for all included sequences. More information is provided in the [Creating a Table of Accession Numbers From All Loci](#CTAN) below.

Finally, one of the main motivations behind SuperCRUNCH was to construct supermatrix datasets from GenBank sequences in an objective, repeatable manner. For most organisms, it would be impossible to build identical supermatrix datasets using subjective criteria. When multiple sequences are available for taxa across loci, the number of possible supermatrices is staggering. As a fun exercise, I created a tool which calculates this number based on the dataset used to generate the supermatrix. I encourage you to try it out! Details are provided in the [Calculating the Possible Number of Supermatrix Combinations](#CSC) below.

---------------

## Selecting Sequences <a name="SS"></a>

The selection of sequences ultimately determines the type of dataset produced. There are two fundamentally different datasets produced by this step:

#### Species-level supermatrices

This type of dataset results from selecting one representative sequence per taxon per locus. The taxa in these datasets can include species and/or subspecies. For a given taxon, this requires selecting a representative sequence for each locus if multiple sequences are available. For a complete supermatrix, this would mean each locus would contain the same number of sequences, which is equal to the number of species included. Species-level supermatrices are typically used for phylogenetic analyses, to reconstruct the evolutionary relationships among the species included in the supermatrix.
    
#### Population-level datasets 

This type of dataset results from retaining all available sequences per taxon. It is population-level or phylogeographic sampling. These datasets can contain high variation in the number of sequences per locus. A population-level dataset can also be composed of vouchered samples of a single species or a group of closely related species. Although the samples may represent the same species, they come from distinct vouchered specimens. The voucher code will result in an identical label for that sample across loci. This allows sequences to be assigned to the same sample, which can be used to produce phylogeographic supermatrices. Population-level datasets can be used for phylogenetic, phylogeographic, and population genetic analyses.

The `Filter_Seqs_and_Species.py` module can be used to produce both of the above datasets. The filtering options associated with both types of datasets is explained in greater detail below.

---------------

## Filter_Seqs_and_Species.py <a name="FSS"></a>

The `Filter_Seqs_and_Species.py` module is used to filter sequences to produce distinct types of datasets, including species-level supermatrices and population-level datasets. This decision is set using the `-s ` flag, with `-s oneseq` producing a species-level supermatrix and `-s allseqs` producing a population-level dataset. A list of taxa to include must be provided (`-t`). By default, subspecies names are included in the searches, but subspecies can be 'turned off' using the `--no_subspecies` flag. For more information on how taxon searches with and without subspecies work, please see the section [here](https://github.com/dportik/SuperCRUNCH/wiki/3:-Assessing-Taxonomy#TSS). `Filter_Seqs_and_Species.py` is designed to work with a directory of locus-specific fasta files. To be recognized, the input fasta files should be labeled as `NAME.fasta` or `NAME.fa`. The `NAME` portion should not contain any periods or spaces, but can contain underscores. A subset of files in the input directory can be analyzed using the `--onlyinclude` flag, which requires the full path to a simple text file containing the names of the files to include (one file name per line).

The available filtering options differ depending on which dataset is selected, so they will be discussed separately to prevent confusion.    


#### Species-level supermatrices

For the species-level supermatrix, a representative sequence must be selected for each taxon for each locus. There are several options for choosing a sequence, which are controlled by a combination of the required `-f ` and `-m ` flags, and the optional `--randomize` and `--vouchered` flags.

+ `-f `: The main options for choosing a sequence are by length (`-f length`) or by translation (`-f translate`). For any type of locus, the sequences can be sorted by length and the longest sequence selected (`-f length`). For coding loci, the sequences can be sorted by length and then translated into all reading frames (`-f translate`). The longest sequence with a valid reading frame (no internal stop codons) will be selected. If no sequences have a valid reading frame, the longest sequence will be selected (rather than exclude the taxon for that locus). For the `-f translate` option, the translation table can be specified using the `--table ` flag. If your dataset contains a mix of loci that need to be filtered differently (e.g., coding mtDNA vs. coding nucDNA vs. noncoding), the `--onlyinclude` flag can be used. This requires the full path to a text file containing the names of the fasta files (one file name per line) to be processed for a particular run. A separate output directory (`-o `) should be specified for each distinct run.

+ `-m `: The required `-m ` flag sets a minimum base pair length required to keep sequences. That is, for any sequence to be selected using the `-f length` or `-f translate` method, it must be longer than the base pair value set by the `-m ` flag. If no sequences are long enough, the taxon will be excluded for that locus. 

+ `--randomize`: This option will change how sequences are initially sorted, resulting in a random choice for sequence selection. When used with `-f length`, a random sequence will be selected from the set available, but that sequence must be greater than the minimum base pair length set by the `-m ` flag. When used with `-f translate`, a random sequence will be selected from only the sequences which pass translation, but that sequence must be greater than the minimum base pair length set by the `-m ` flag.

+ `--vouchered`: If this flag is used, only sequences that have a voucher tag will be considered for the above filtering options. The voucher field is present in the original description line (`voucher`, `isolate`, or `strain`), and produces a `Voucher_[ID]` tag in the description line during the `Parse_Loci.py` module. This is generally not recommended for creating species-level supermatrices, but could be useful under certain circumstances.

#### Population-level datasets 

For population-level datasets, there is no need to select one sequence per taxon per locus - all sequences are retained. However, there are still some filters that can be used to ensure only high-quality sequences are retained. The required `-f ` and `-m ` flags, as well as the optional `--vouchered` flag, can be used to control this filtering. The optional `--randomize` flag will have no effect on population-level datasets.

+ `-f `: The main options for choosing a sequence are by length (`-f length`) or by translation (`-f translate`). For population-level datasets, only the translation option will have any effect. If the `-f length` option is used, all sequences will be retained. If the `-f translate` option is used, all sequences that pass translation will be retained. For the `-f translate` option, the translation table can be specified using the `--table ` flag. If your dataset contains a mix of loci that need to be filtered differently (e.g., coding mtDNA vs. coding nucDNA vs. noncoding), the `--onlyinclude` flag can be used. This requires the full path to a text file containing the names of the fasta files (one file name per line) to be processed for a particular run. A separate output directory (`-o `) should be specified for each distinct run.

+ `-m `: The required `-m ` flag sets a minimum base pair length required to keep sequences. For population-level datasets, this will simply eliminate sequences that are shorter than the base pair value set by the `-m ` flag.

+ `--vouchered`: If this flag is used, only sequences that have a voucher tag will be retained. The voucher field is present in the original description line (`voucher`, `isolate`, or `strain`), and produces a `Voucher_[ID]` tag in the description line during the `Parse_Loci.py` module. **This option is extremely useful for reconstructing phylogeographic datasets, especially if the starting sequences come from a single study.** The voucher code will result in an identical label for that sample across loci. This allows sequences to be assigned to the same sample, which can be used to produce cohesive phylogeographic datasets and phylogeographic supermatrices. 

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the fasta files to filter by species and sequence.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-s <choice>` or `--seq_selection <choice>`

> **Required**: Select one representative sequence per taxon or select all sequences available per taxon. Choices = *oneseq, allseqs*.

##### `-f <choice>` or `--seq_filter <choice>` 

> **Required**: Strategy for filtering sequence data, particularly for selecting one representative sequence using the -s 'oneseq' option. If the `-s allseqs` option is desired, use `-f length`. Choices = *translate, length*.

##### `-m <integer>` or `--min_length <integer>`

> **Required**: An integer for the minimum number of base pairs required to keep a sequence (ex. 150).

##### `-t <path-to-file>` or `--taxa <path-to-file>`

> **Required**: The full path to a text file containing all taxon names to cross-reference in the fasta file(s).

##### `--no_subspecies`

> **Optional**: Ignore subspecies labels in both the taxon names file and the fasta file.

##### `--randomize`

> **Optional**: For taxa with multiple sequences, shuffle order randomly. Overrides initial sorting by length for sequence selection step.

##### `--vouchered`

> **Optional**: Select only sequences that contain a Voucher_[ID] tag in the description line (inserted by `Parse_Loci.py` module).

##### `--table <choice>`

> **Required for** `-f translate`: Specifies translation table. Choices = *standard, vertmtdna, invertmtdna, yeastmtdna, plastid*, or any integer *1-31*.

##### `--onlyinclude`

> **Optional**: The full path to a text file containing the names of the fasta files to process for this run.

##### `--quiet`

> **Optional**: Show less output while running (useful when filtering many, many loci).


### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Enforcing Minimum Sequence/Taxon Requirement <a name="MTR"></a>

---------------

## Fasta_Filter_by_Min_Seqs.py <a name="FBMS"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory of fasta files.

##### `--min_seqs <integer>`

> **Required**: The minimum number of taxa/sequences required.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Optional**: The full path to an existing directory to copy files passing the filter.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Creating a Table of Accession Numbers From All Loci <a name="CTAN"></a>


The table can be created from a dataset which contains one sequence per locus for each taxon. Althoug

---------------

## Make_Acc_Table.py <a name="MAT"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-s <path-to-file>` or `--subspecies <path-to-file>`

> **Optional**: If subspecies names are to be included, this should be the full path to a text file containing all subspecies names to cross-reference in the fasta file. This can be the same taxon list used in earlier steps.

##### `--voucherize`

> **Optional**: If a 'Voucher_[ID]' entry is included in the sequence description, append the ID component to the end of the species/subspecies label (e.g., Hyperolius_nitidulus_MVZ236473). The Voucher_[ID] field is generated by the `Parse_Loci.py` module.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Calculating the Possible Number of Supermatrix Combinations <a name="CSC"></a>

---------------

## Infer_Supermatrix_Combinations.py <a name="ISC"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>` 

> **Required**: The full path to a directory which contains all the [locus]_species_log.txt files. This should be the Results/Taxon-Log-Files/ output directory from the `Filter_Seqs_and_Species.py` module.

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
