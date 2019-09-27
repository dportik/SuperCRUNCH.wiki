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

+ `-f `: The main options for choosing a sequence are by length (`-f length`) or by translation (`-f translate`). For population-level datasets, only the translation option will have any effect. If the `-f length` option is used, all sequences will be retained. If the `-f translate` option is used, only sequences that pass translation will be retained. For the `-f translate` option, the translation table can be specified using the `--table ` flag. If your dataset contains a mix of loci that need to be filtered differently (e.g., coding mtDNA vs. coding nucDNA vs. noncoding), the `--onlyinclude` flag can be used. This requires the full path to a text file containing the names of the fasta files (one file name per line) to be processed for a particular run. A separate output directory (`-o `) should be specified for each distinct run.

+ `-m `: The required `-m ` flag sets a minimum base pair length required to keep sequences. For population-level datasets, this will simply eliminate sequences that are shorter than the base pair value set by the `-m ` flag.

+ `--vouchered`: If this flag is used, only sequences that have a voucher tag will be retained. The voucher field is present in the original description line (`voucher`, `isolate`, or `strain`), and produces a `Voucher_[ID]` tag in the description line during the `Parse_Loci.py` module. **This option is extremely useful for reconstructing phylogeographic datasets, especially if the starting sequences come from a single study.** The voucher code will result in an identical label for that sample across loci. This allows sequences to be assigned to the same sample, which can be used to produce cohesive phylogeographic datasets and phylogeographic supermatrices. 

### Basic Usage:

```
python Filter_Seqs_and_Species.py -i <input directory> -o <output directory> -s <choice> -f <dataset choice> -m <minimum base pair length> -t <taxon file>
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
python Filter_Seqs_and_Species.py -i Filter-seqs/Input/ -o Filter-seqs/Output/ -s oneseq -f length -m 400 -t Filter-seqs/Taxon-List.txt 
```
> Above command will create a species-level supermatrix using the length method with a minimum base pair length of 400, using the taxon list `Taxon-List.txt`, with subspecies allowed. 

```
python Filter_Seqs_and_Species.py -i Filter-seqs/Input/ -o Filter-seqs/Output/ -s oneseq -f length -m 400 -t Filter-seqs/Taxon-List.txt --randomize --no_subspecies
```
> Above command will create a species-level supermatrix using the length + randomize method (a true random selection) with a minimum base pair length of 400, using the taxon list `Taxon-List.txt` with the `--no_subspecies` option.

```
python Filter_Seqs_and_Species.py -i Filter-seqs/Input/ -o Filter-seqs/Output/ -s oneseq -f translate -m 200 -t Filter-seqs/Taxon-List.txt --no_subspecies --table standard --onlyinclude Filter-seqs/Nuc_File_List.txt --quiet 
```
> Above command will create a species-level supermatrix using the translation method with standard code and a minimum base pair length of 200, using the taxon list `Taxon-List.txt` with the `--no_subspecies` option. It will only run for the fasta files included in the `Nuc_File_List.txt` file. The `--quiet` flag will make the screen output less verbose.

```
python Filter_Seqs_and_Species.py -i Filter-seqs/Input/ -o Filter-seqs/Output/ -s allseqs -f length -m 400 -t Filter-seqs/Taxon-List.txt 
```
> Above command will create a population-level dataset using the length method with a minimum base pair length of 400, using the taxon list `Taxon-List.txt`, with subspecies allowed. 

```
python Filter_Seqs_and_Species.py -i Filter-seqs/Input/ -o Filter-seqs/Output/ -s allseqs -f translate -m 200 -t Filter-seqs/Taxon-List.txt --no_subspecies --table vertmtdna --onlyinclude Filter-seqs/mtDNA_File_List.txt
```
> Above command will create a population-level dataset using the translation method with vertebrate mitochondrial code and a minimum base pair length of 200, using the taxon list `Taxon-List.txt` with the `--no_subspecies` option. It will only run for the fasta files included in the `mtDNA_File_List.txt` file. 

### Outputs:

Several outputs are created in the output directory specified. 

+ **Directory** `/Accession-Number-Files` - For each locus, this directory contains two files: `NAME_accession_list_by_species.txt` and `NAME_accessions_for_BatchEntrez.txt`. 

The `NAME_accession_list_by_species.txt` file contains a list of accession numbers for all the sequences available for a given taxon. Here are the partial contents of such a file:
    
```
Acanthosaura armata	AB266452.1, NC_014175.1
Acanthosaura crucigera	AB031963.1
Acanthosaura lepidogaster	KR092427.1
Agama impalearis	AB271238.1, KT005791.1
Amblyrhynchus cristatus	KR350814.1, KR350815.1, KR350816.1, KR350817.1, KR350823.1, KR350824.1, KR350825.1, KR350826.1, KR350827.1, KR350828.1, KR350829.1, KR350830.1, KR350831.1, KR350832.1, KR350833.1, KR350834.1, KR350835.1, KR350836.1, KR350837.1, KT277937.1, NC_028031.1
```

The `LOCUS_accessions_for_BatchEntrez.txt` file contains a simple list of all accession numbers for all the sequences available for all taxa. Here are the partial contents of such a file:

```
AB266452.1
NC_014175.1
AB031963.1
KR092427.1
AB271238.1
KT005791.1
KR350814.1
KR350815.1
KR350816.1
KR350817.1
KR350823.1
KR350824.1
KR350825.1
KR350826.1
KR350827.1
KR350828.1
KR350829.1
KR350830.1
KR350831.1
KR350832.1
KR350833.1
KR350834.1
KR350835.1
KR350836.1
KR350837.1
KT277937.1
NC_028031.1
```

+ **Directory** `/Taxon-Log-Files` - For each locus, this directory contains a summary file `NAME_species_log.txt` that contains the following columns: 
    + Taxon - The taxon name for this sequence.
    + Acession - The accession number of the sequence selected for this taxon (species-level supermatrix) or simply the sequence in that row (population-level dataset).
    + SeqLength - The length of the sequence corresponding to this accession number.
    + Vouchered - A `yes` or `no` as to whether the sequence contained a Voucher_[ID] tag.
    + PassedTranslation - A `yes` or `no` as to whether the sequence passed translation for `-f translate` or a `NA` for `-f length`.
    + SeqsAvailable - The number of alternative sequences available for this taxon.

Here is an example from using the `-s oneseq` and `-f length` options:
```
Taxon	Acession	SeqLength	Vouchered	PassedTranslation	SeqsAvailable
Acanthosaura armata	AB266452.1	833	no	NA	2
Acanthosaura crucigera	AB031963.1	360	no	NA	1
Acanthosaura lepidogaster	KR092427.1	834	no	NA	1
Agama impalearis	KT005791.1	338	yes	NA	2
Amblyrhynchus cristatus	KT277937.1	944	no	NA	21
```

Here is an example from using the `-s oneseq` and `-f length` options:
```
Taxon	Acession	SeqLength	Vouchered	PassedTranslation	SeqsAvailable
Acanthosaura lepidogaster	JF806003.1	630	no	yes	1
Agama agama	DQ340698.1	688	yes	yes	4
Amblyrhynchus cristatus	KR350716.1	620	yes	yes	3
Amphibolurus muricatus	KF871470.1	718	yes	yes	61
Amphibolurus norrisi	KF871494.1	718	yes	yes	1
```

Here is an example from using the `-s allseqs` and `-f length` options:

```
Callisaurus draconoides bogerti	DQ001804.1	1087	yes	NA	2
Callisaurus draconoides bogerti	EU543757.1	1087	no	NA	2
Callisaurus draconoides brevipes	DQ001803.1	1082	yes	NA	1
Callisaurus draconoides carmenensis	DQ001780.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001782.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001784.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001785.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001790.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001793.1	1087	yes	NA	17
Callisaurus draconoides carmenensis	DQ001781.1	1086	yes	NA	17
Callisaurus draconoides carmenensis	EU543755.1	1083	no	NA	17
Callisaurus draconoides carmenensis	DQ001783.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001786.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001787.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001788.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001789.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001791.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001792.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001794.1	1076	yes	NA	17
Callisaurus draconoides carmenensis	DQ001795.1	1076	yes	NA	17
```


+ **Directory** `/Filtered-Fasta-Files` - For each locus, this directory contains a fasta file with the sequences that passed the sequence selection filtering. If the `-s oneseq` was used, the file will be called `NAME_oneseq.fasta`. If the `-s allseqs` option was used, the file will be called `NAME_allseqs.fasta`. These files should be used for the downstream steps.

---------------

## Enforcing Minimum Sequence/Taxon Requirement <a name="MTR"></a>

Following the sequence selection step, there will likely be a reduction in the number of sequences in the filtered locus-specific fasta files (especially for supermatrices). At this point, there may be loci for which there simply aren't enough data to make them worth including. For a supermatrix, this translates to the number of species present for a locus, but for population-level datasets this is the actual number of retained sequences. It is easy to set a minimum threshold for the number of taxa/sequences and apply it to all loci, removing those which fall below the threshold.

---------------

## Fasta_Filter_by_Min_Seqs.py <a name="FBMS"></a>


The purpose of the `Fasta_Filter_by_Min_Seqs.py` module is to examine fasta files for the number of sequences contained within. If taxa are represented by a single sequence, this is equivalent to the number of taxa. Running the script with only the `-i ` and `--min_seqs` flags will simply print the number of fasta files passing and failing the minimum sequence filter. The minimum number of sequences is an integer specified using the `--min_seqs` flag. Running this module with the `-i `, `--min_seqs`, and the optional `-o ` flags will copy the fasta files that pass the minimum sequence filter to the output directory specified with the `-o ` flag.

`Fasta_Filter_by_Min_Seqs.py` is designed to work with a directory of locus-specific fasta files. To be recognized, the input fasta files should be labeled as `NAME.fasta` or `NAME.fa`. The `NAME` portion should not contain any periods or spaces, but can contain underscores. 

### Basic Usage:

To simply show results on screen (no files copied):

```
python Fasta_Filter_by_Min_Seqs.py -i <input directory> --min_seqs <minimum sequences required>
```

To show results and copy files passing filter to output directory:

```
python Fasta_Filter_by_Min_Seqs.py -i <input directory> --min_seqs <minimum sequences required> -o <output directory>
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
python Fasta_Filter_by_Min_Seqs.py -i bin/Min-Seqs/Input --min_seqs 50
```
> Above command will assess how many fasta files present in the input directory `bin/Min-Seqs/Input` have greater than or equal to 50 sequences, and print this to the screen.

```
python Fasta_Filter_by_Min_Seqs.py -i bin/Min-Seqs/Input --min_seqs 50 -o bin/Min-Seqs/Output
```
> Above command will assess how many fasta files present in the input directory `bin/Min-Seqs/Input` have greater than or equal to 50 sequences, print this to the screen, and copy the files that passed to the designated output directory `bin/Min-Seqs/Output`.

### Outputs:

If the module is run without the output directory flag (`-o `), no outputs are produced. The information is simply printed to the screen. If the output directory flag (`-o `) is specified, the following directory will be created in the output directory:

+ **Directory** `/Filtered-Fasta-Files` - This directory will contain all the fasta files that passed the minimum sequence threshold.

Here is an example of the information printed to the screen:

```
python Fasta_Filter_by_Min_Seqs.py -i bin/07-Filter-seqs/Output/Results/Filtered-Fasta-Files --min_seqs 100


Found 67 total fasta files.
Processing...


56 fasta files passed the minimum sequence filter (>=100 seqs).
11 fasta files failed the minimum sequence filter (>=100 seqs).




--------------------------------------------------------------------------------------

Finished. Elapsed time : 0:00:02.740741 (H:M:S)

--------------------------------------------------------------------------------------
```

If the number of loci retained is too low, it is trivial to re-run the module with different minimum sequence thresholds to find an appropriate value. Here is the same dataset with a lower threshold:

```
python Fasta_Filter_by_Min_Seqs.py -i bin/07-Filter-seqs/Output/Results/Filtered-Fasta-Files --min_seqs 30


Found 67 total fasta files.
Processing...


61 fasta files passed the minimum sequence filter (>=30 seqs).
6 fasta files failed the minimum sequence filter (>=30 seqs).




--------------------------------------------------------------------------------------

Finished. Elapsed time : 0:00:00.030574 (H:M:S)

--------------------------------------------------------------------------------------

```


After the ideal value is found, the `-o ` flag can be used to copy the fasta files passing the filter to the relevant output directory.

---------------

## Creating a Table of Accession Numbers From All Loci <a name="CTAN"></a>

Organizing GenBank accession numbers for large projects can be exceptionally challenging. SuperCRUNCH includes a module called `Make_Acc_Table.py` that automates this process, resulting in a formatted table with rows representing species, subspecies, or vouchered specimens, and the columns representing loci. This table will only be created from a dataset which contains one sequence per locus for each taxon. If multiple sequences exist for a given taxon (species or vouchered specimen) for a given locus (as with some population-level datasets), this will result in an error.

---------------

## Make_Acc_Table.py <a name="MAT"></a>

The `Make_Acc_Table.py` module is a tool for extracting taxon and accession number information from a directory of fasta files, for the purpose of creating a table of GenBank accession numbers.

A comprehensive list of taxa is collected across all fasta files in the directory. The taxon names recovered are two-part by default (e.g., Genus species). To include three-part names (e.g., Genus species subspecies), the optional `-s` flag can be used. This requires the full path to a taxon names file. This taxon names file can contain a mix of two-part and three-part names, and can be the same file used for earlier steps, but only the three-part names are used to aid the searches in `Make_Acc_Table.py`. If this is a vouchered data set (produced from the  `Filter_Seqs_and_Species.py` module using the `--voucherize` option), the `--voucherize` flag should also be used here to construct the taxon labels with the voucher information present. This will produce an accession table where each entry is a taxon + voucher label, rather than just  a taxon label. Examples of both types are shown below. If a vouchered data set is run without the `--voucherize` flag, an error will be thrown indicating duplicate taxon labels are present within a single fasta file, or that multiple sequences are available for the taxon.

The final table is written with species, subspecies, or vouchered specimen labels in the first column (sorted alphabetically) and the remaining columns represent the loci (also sorted alphabetically by fasta file name). The rows will either be filled with accession numbers if the sequence is present, or with dashes if there is missing data.

This tool can be used on unaligned or aligned fasta files, as long as they contain full description lines for sequences.

`Make_Acc_Table.py` is designed to work with a directory of locus-specific fasta files. To be recognized, the input fasta files should be labeled as `NAME.fasta` or `NAME.fa`. The `NAME` portion should not contain any periods or spaces, but can contain underscores. 


### Basic Usage:

```
python -i <input directory> -o <output directory> 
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
python Make_Acc_Table.py -i bin/Acc-table/Input -o bin/Acc-table/Output
```
> Above command will create an accession table from all fasta files present in `bin/Acc-table/Input` and write the outputs to the designated output directory. By default, subspecies labels will be ignored.

```
python Make_Acc_Table.py -i bin/Acc-table/Input -o bin/Acc-table/Output -s bin/Acc-table/Taxon-list.txt
```
> Above command will create an accession table from all fasta files present in `bin/Acc-table/Input` and write the outputs to the designated output directory. The taxon labels will include any subspecies labels present in the file `Taxon-list.txt`.

```
python Make_Acc_Table.py -i bin/Acc-table/Input -o bin/Acc-table/Output --voucherize
```
> Above command will create an accession table from all fasta files present in `bin/Acc-table/Input` and write the outputs to the designated output directory. The taxon labels will include the voucher codes, so that the same species can be represented by many uniquely labeled samples. 


### Outputs:

Several outputs are created in the output directory specified:

+ **File** `Taxon_Summary.txt` - A two-column file which contains the taxon label and the number of sequences present in the supermatrix. In other words, the taxon and the number of loci for that taxon.

Example output for a species-level supermatrix dataset:
```
Taxon	Loci
Acanthocercus_adramitanus	4
Acanthocercus_annectens	6
Acanthocercus_atricollis	6
Acanthocercus_cyanogaster	6
Acanthocercus_yemensis	8
Acanthosaura_armata	7
Acanthosaura_capra	2
Acanthosaura_crucigera	5
Acanthosaura_lepidogaster	44
```
Example output for a population-level vouchered dataset:
```
Taxon	Loci
Trachylepis_aurata_ZFMK75837	4
Trachylepis_aurata_ZFMK84085	4
Trachylepis_punctulata_MBUR00322	4
Trachylepis_punctulata_MCZA38906	4
Trachylepis_punctulata_MCZA38924	4
Trachylepis_sulcata_AMB4288	4
Trachylepis_sulcata_AMB4291	1
Trachylepis_sulcata_AMB4596	4
Trachylepis_sulcata_AMB4620	4
Trachylepis_sulcata_AMB4693	3
Trachylepis_sulcata_AMB4766	4
Trachylepis_sulcata_AMB4767	4
Trachylepis_sulcata_AMB4782	4
```

+ **File** `GenBank_Accession_Table.txt` - The actual table of taxa and accession numbers.

Example output for a species-level supermatrix dataset:
```
Taxon	12S	16S	ADNP	AHR	AKAP9	BACH1
Acanthocercus adramitanus	-	KU097507.1	-	-	-	-
Acanthocercus annectens	-	JX668129.1	-	-	-	-
Acanthocercus atricollis	-	JX668132.1	-	-	-	-
Acanthocercus cyanogaster	-	JX668135.1	-	-	-	-
Acanthocercus yemensis	-	JX668140.1	-	-	-	-
Acanthosaura armata	AB266452.1	AB266452.1	-	-	-	-
Acanthosaura capra	-	-	-	-	-	-
Acanthosaura crucigera	AB031963.1	MG935713.1	-	-	-	-
Acanthosaura lepidogaster	KR092427.1	KR092427.1	JF818219.1	JF818274.1	JF805815.1	JF805886.1
```

Example output for a population-level vouchered dataset:
```
Taxon	EXPH5_extracted_allseqs	KIF24_extracted_allseqs	ND2_extracted_allseqs	RAG1_extracted_allseqs	
Trachylepis aurata ZFMK75837	GU931406.1	GU931476.1	GU931545.1	GU931613.1
Trachylepis aurata ZFMK84085	GU931407.1	GU931477.1	GU931546.1	GU931614.1
Trachylepis punctulata MBUR00322	GU931414.1	GU931543.1	GU931612.1	GU931679.1
Trachylepis punctulata MCZA38906	GU931413.1	GU931542.1	GU931611.1	GU931678.1
Trachylepis punctulata MCZA38924	GU931415.1	GU931541.1	GU931610.1	GU931677.1
Trachylepis sulcata AMB4288	HQ829667.1	HQ829699.1	HQ829735.1	HQ829771.1
Trachylepis sulcata AMB4291	-	-	HQ829736.1	-
Trachylepis sulcata AMB4596	GU931439.1	GU931483.1	GU931552.1	GU931620.1
Trachylepis sulcata AMB4620	GU931440.1	GU931484.1	GU931553.1	GU931621.1
Trachylepis sulcata AMB4693	-	HQ829700.1	HQ829737.1	HQ829772.1
Trachylepis sulcata AMB4766	GU931437.1	GU931485.1	GU931554.1	GU931622.1
Trachylepis sulcata AMB4767	GU931438.1	GU931486.1	GU931555.1	GU931623.1
Trachylepis sulcata AMB4782	GU931442.1	GU931487.1	GU931556.1	GU931624.1
```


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
