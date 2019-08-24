# Assessing Taxonomy

+ [Overview](#O)
+ [Creating a Taxon List](#CTL)
+ [Getting a Taxon List Directly from Fasta Files](#GTL)
    + [Fasta_Get_Taxa.py](#FGT)
+ [Identifying Taxonomy Conflicts](#ITC)
    + [Taxa_Assessment.py](#TA)
+ [Resolving Taxonomy Conflicts](#RTC)
    + [Rename_Merge.py](#RM)

---------------

## **Overview** <a name="O"></a>

SuperCRUNCH allows any taxonomy to be used in analyses. Ideally, this user-supplied taxonomy will match the taxon names present in the sequence records. However, for many reasons the user-supplied taxonomy could also strongly conflict with the sequence record labels. Given that taxon names are required for most initial steps in SuperCRUNCH, it is important to understand how compatible the user-supplied taxonomy is with the sequence records. This section deals with how to create a taxon list from external sources, obtain taxon names directly from sequence records, and how to identify and resolve taxonomy conflicts. 

---------------

## Creating a Taxon List <a name="CTL"></a>

SuperCRUNCH requires a list of taxon names that is used for filtering sequences. One option for obtaining a set of taxon names is the NCBI Taxonomy Browser, which is a general use database. In many cases there are specific databases dedicated to major organismal groups, for example the [Reptile Database](http://www.reptile-database.org/), [AmphibiaWeb](https://amphibiaweb.org/), and [Amphibian Species of the World](http://research.amnh.org/vz/herpetology/amphibia/), which usually contain up-to-date taxonomies in a downloadable format. 

The taxon list required is a simple text file which contains one taxon name per line. The file can contain a mix of species (two-part) and subspecies (three-part) names, and components of the name should be separated by a space (rather than undescores). Below are some example contents from suitable taxon list files.

Partial contents of a list containing species (two-part) names:

```
Lygodactylus regulus
Lygodactylus rex
Lygodactylus roavolana
Lygodactylus scheffleri
Lygodactylus scorteccii
Lygodactylus somalicus
```

Partial contents of a list containing species (two-part) and subspecies (three-part) names:

```
Leycesteria crocothyrsos
Leycesteria formosa
Linnaea borealis americana
Linnaea borealis borealis
Linnaea borealis longiflora
```

Note that the three-part name does not require an actual subspecies name (e.g., `Hyperolius balfouri viridistriatus`). It could also consist of a numerical code in the third position (e.g., `Hyperolius balfouri CAS256943`). Both types are considered valid three-part names, and using the subspecies options in various steps would allow you to search for either type. This is particularly useful for local sequences. 

SuperCRUNCH offers the option to exclude subspecies from searches. If this option is invoked, a three-part name is reduced to a two-part name during searches. Because of this option, a taxon list can contain a mix of species and subspecies names even if subspecies are not desired in the analysis. They can be ignored. The effects of this option with different types of taxon lists is explained in the [Identifying Taxonomy Conflicts](#ITC) section.

---------------

## Getting a Taxon List Directly from Fasta Files <a name="GTL"></a>

In some cases it may be desirable to obtain a list of taxon names directly from a fasta file of sequence records. This option is available using the `Fasta_Get_Taxa.py` module, which is described below. This is most useful for files that contain a limited number of taxa, because the names will need to be carefully reviewed for potential errors.

---------------

## Fasta_Get_Taxa.py <a name="FGT"></a>

The goal of this module is to search through all fasta files in a directory attempt to construct all possible species (two-part) and subspecies (three-part) names directly from the description lines. There are several filters in place to try to prevent spurious names from being produced, but this is an inherently imperfect process. Although the filters should work relatively well for constructing species (two-part) names, the subspecies (three-part) names are a much more difficult problem. The resulting subspecies list will likely contain some errors. In addition, if multiple names representing the same taxon are present (synonymies), they will all be written to the taxon list. **For these reasons, the resulting taxon lists should be carefully inspected before using them for any other purpose.** After inspection, names resulting from this module can be used to create a taxon list for downstream steps. 

In some cases (such as population level data) it may be desirable to obtain a three-part name such as `Genus species samplecode`, rather than `Genus species subspecies`, where the `samplecode` component may be a museum code or other numerical identifier. This can be obtained by using the optional `--numerical` flag. When the `--numerical` flag is not used, a subspecies label will automatically be excluded if the third component contains any numbers. That is, a three-part name will only be constructed if each component is strictly alphabetical.


### Basic Usage:

```
python Fasta_Get_Taxa.py -i <directory with fasta file(s)> -o <output directory>
```

### Argument Explanations:

##### `-i <path-to-directory>`

> **Required**: The full path to a directory with fasta file(s). Input fasta files should be labeled as 'NAME.fasta' or 'NAME.fa'. The NAME portion should not contain any periods or spaces, but can contain underscores.

##### `-o <path-to-directory>`

> **Required**: The full path to an existing directory to write output files.

##### `--numerical`

> **Optional**: Allows the third part of a name to also contain numbers and special characters, rather than just letters. Useful for samples of the same species with museum/field codes or other unique identifiers immediately following the species label.

### Example Usage:

```
python Fasta_Get_Taxa.py -i bin/FastaSet/ -o bin/FastaSet/Output/
```
> The above command will find all possible two-part and three-part names present across all the fasta files present in the `bin/FastaSet/` directory. Outputs are written to `bin/FastaSet/Output/`.

```
python Fasta_Get_Taxa.py -i bin/FastaSet/ -o bin/FastaSet/Output/ --numerical
```
> The above command will find all possible two-part and three-part names present across all the fasta files present in the `bin/FastaSet/` directory. The three-part names will be constructed using third components that can also contain numbers. Outputs are written to `bin/FastaSet/Output/`.

### Outputs:

Two output files are created in the specified output directory, including:

+ `Species_Names.txt`: List of unique two-part names constructed from record descriptions. If records are labeled correctly this should correspond to the genus and species. This file should be inspected.
+ `Subspecies_Names.txt`: List of unique three-part names constructed from record descriptions. If records actually contain subspecies labels they will be captured in this list, however if the records only contain a typical species (two-part) names then spurious names may be produced. This file should be VERY carefully inspected. If the `--numerical` flag is used, the third component may also be museum or field codes, or other alpha-numerical identifiers.


---------------

## Identifying Taxonomy Conflicts <a name="ITC"></a>

---------------

## Taxa_Assessment.py <a name="TA"></a>

---------------

## Resolving Taxonomy Conflicts <a name="RTC"></a>

---------------

## Rename_Merge.py <a name="RM"></a>





-----------

Last updated: August, 2019

For SuperCRUNCH v1.2
