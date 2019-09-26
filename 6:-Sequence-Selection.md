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

The sequence selection stage of SuperCRUNCH allows you to construct different types of datasets, including traditional species-level supermatrices as well as population-level datasets. There are a variety of methods for sorting and filtering sequences. These methods are perhaps most important for constructing supermatrices, where a single representative sequence often must be chosen from a pool of available sequences for each taxon for each locus. Here, the longest sequence can be selected or a random selection can be made, and a minimum length filter is applied. Additional filters are also available, which can affect both supermatrix and population-level datasets. These filters include requiring the identification of at least one error-free reading frame to retain a coding sequence, or only including sequences which have associated voucher information. The latter option, which only retains vouchered sequences, is particularly useful for constructing phylogeographic datasets. Extensive documentation for this key step is available in the [Selecting Sequences](#SS) section below.

Following the sequence selection step, there will likely be a reduction in the number of sequences in the filtered locus-specific fasta files (especially for supermatrices). At this point, there may be loci for which there simply aren't enough data to make them worth including. For a supermatrix, this translates to the number of species present for a locus, but for population-level datasets this is the actual number of retained sequences. It is easy to set a minimum threshold for the number of taxa/sequences and apply it to all loci, removing those which fall below the threshold. More details are provided in the [Enforcing Minimum Sequence/Taxon Requirement](#MTR) section below.

A major challenge of working with GenBank data is organizing the accession numbers for publication, which allows the dataset to be reproduced. This process can be performed automatically using SuperCRUNCH, which will produce a table containing all taxa and their corresponding accession numbers for all included sequences. More information is provided in the [Creating a Table of Accession Numbers From All Loci](#CTAN) below.

Finally, one of the main motivations behind SuperCRUNCH was to construct supermatrix datasets from GenBank sequences in an objective, repeatable manner. For most organisms, it would be impossible to build identical supermatrix datasets using subjective criteria. When multiple sequences are available for taxa across loci, the number of possible supermatrices is staggering. As a fun exercise, I created a tool which calculates this number based on the dataset used to generate the supermatrix. I encourage you to try it out! Details are provided in the [Calculating the Possible Number of Supermatrix Combinations](#CSC) below.

---------------

## Selecting Sequences <a name="SS"></a>

---------------

## Filter_Seqs_and_Species.py <a name="FSS"></a>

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
