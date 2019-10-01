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

**NEW** - Alignments can be assessed for sequence length variation. For each alignment, the sequence lengths are used to calculate the mean, minimum, maximum, standard deviation, and coefficient of variation. The aligned sequence length coefficient of variation (ASL-CV; Portik & Wiens, in review) is a standardized measure for comparing length variation across alignments, with higher ASL-CV values indicating greater variability in sequence lengths. More details are provided in the [Calculate Sequence Length Heterogeneity Statistics](#CSLH) section.


---------------

## Relabel Sequence Records <a name="RSR"></a>

Up to this point, the sequences used in other SuperCRUNCH steps have been labeled using modified versions of the original description line (containing an accession, taxon label, gene description, voucher code, etc.). Many downstream programs are unable to use these long labels, and so they require conversion to a simpler format. Relabeling can be performed in SuperCRUNCH using several different options. For example, sequences can be labeled using:

+ A taxon name. This option can include species (two-part) and subspecies (three-part) names. This will allow alignments to be concatenated.

+ An accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name.

+ A combination of a taxon name (species, subspecies) and an accession number. This will NOT allow alignments to be concatenated, but guarantees all sequences present in a particular alignment will have a unique name.

+ A combination of a voucher code and any of the above three options. The `taxon + voucher` names could allow for concatenation (e.g., for phylogeographic studies), but the `accession + voucher` names or `voucher + taxon + accession` names will not. 

The relabeling strategy selected will depend on the type of dataset being produced. For example, a species-level supermatrix would require all sequences be labeled with a taxon name to allow for concatenation. A population-level dataset for a single species could be labeled by accession number, or by taxon + accession number. This will ensure all sequences within an alignment are given a unique name, but it will not allow them to be linked across loci. To link samples in a population-level dataset, the voucher option can be used in combination with the taxon name option. Clear examples for all options are provided below.


---------------

## Fasta_Relabel_Seqs.py <a name="FRS"></a>

This module will relabel the sequences within fasta files based on the naming scheme chosen. 

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>` or `--indir <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>` or `--outdir <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-r <choice>` or `--relabel <choice>`

> **Required**: The strategy for relabeling sequence records. Choices = *species, accession, species_acc*.

##### `-s <path-to-file>` or `--subspecies <path-to-file>`

> **Optional**: Allows subspecies names to be included in the relabeling. This flag requires a full path to a text file containing all subspecies names to cross-reference in the fasta file(s).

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
