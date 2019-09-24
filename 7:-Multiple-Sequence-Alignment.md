**Currently in revision for v1.2, check back soon!**

# Multiple Sequence Alignment

+ [Overview](#O)
+ [Ensuring Sequences are in Correct Orientation](#ESCO)
    + [Adjust_Direction.py](#AD)
+ [Identify and Adjust Reading Frames](#IARF)
    + [Coding_Translation_Tests.py](#CTT)
+ [Perform Multiple Sequence Alignment](#MSA)
    + [Align.py](#A)
    






---------------

## **Overview** <a name="O"></a>



---------------

## Ensuring Sequences are in Correct Orientation <a name="ESCO"></a>

---------------

## Adjust_Direction.py <a name="AD"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `--threads <integer>`

> **Optional**: Specify number of threads to use for MAFFT (default is one).

##### `--accurate`

> **Optional**: Use --adjustdirectionaccurately MAFFT implementation, rather than --adjustdirection.

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Identify and Adjust Reading Frames <a name="IARF"></a>

---------------

## Coding_Translation_Tests.py <a name="CTT"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory which contains "
                            "the input fasta files.

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `--table <choice>`

> **Required**: Specifies translation table to use for all files. Choices = *standard, vertmtdna, invertmtdna, yeastmtdna, plastid*, or any integer *1-31*.

##### `--rc`

> **Optional**: In addition to forward frames, examine reverse complement during translation tests.

##### `--onlyinclude <path-to-file>`

> **Optional**: The full path to a text file containing the names of the fasta files to process for this run.

##### `--quiet`

> **Optional**: Show less output while running (useful when filtering many loci).

### Example Usage:

```
python 
```
> Above command will .

### Outputs:

Several outputs are created in the output directory specified. 

---------------

## Perform Multiple Sequence Alignment <a name="MSA"></a>

---------------

## Align.py <a name="A"></a>

### Basic Usage:

```
python 
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory which contains the input fasta files.

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `-a <choice>`

> **Required**: Specify whether alignment is by mafft, macse, muscle, or clustalo. If macse must provide flags `--mpath` and `--table`. Selecting `all` will run mafft, muscle, and clustalo sequentially. Choices = *mafft, macse, muscle, clustalo, all*.

##### `--accurate`

> **Optional**: Specifies mafft, clustalo, or macse to use more thorough search settings.

##### `--threads <integer>`

> **Optional**: Specify number of threads to use for mafft and/or clustalo.

##### `--mpath <path-to-file>`

> **Required for MACSE**: Full path to a `macse.jar` file.

##### `--table <choice>`

> **Required for MACSE**: Specifies translation table for macse. Choices = *standard, vertmtdna, invertmtdna, yeastmtdna, plastid*, or any integer *1-6, 9-16, 21-23*.

##### `--mem <integer>`

> **Optional for MACSE**: An integer to assign additional memory to macse (in GB). Default = 1.

##### `--pass_fail`

> **Optional for MACSE**: Specifies macse to use two fasta files for dual file alignment. See documentation for details.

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
