Currently in revision for v1.2, check back soon!

# Parsing Loci

+ [Overview](#O)
+ [Obtaining Loci Search Terms](#OLST)
    + [How do loci searches work?](#HDLSW)
    + [How do I know how well my search terms are performing?](#HSTP)
    + [What's the best strategy for recovering mitochondrial genes?](#RMG)
    + [How do I search for UCE loci?](#SFUL)
+ [Building Fasta Files for Loci Available](#BFF)
    + [Parse_Loci.py](#PL)

---------------

## **Overview** <a name="O"></a>

SuperCRUNCH can be used to find sequences based on a list of taxon names and a list of locus search terms, and build individual fasta files for each locus included. These fasta files are the targets for all downstream steps, including similarity searches, sequence selection, and alignment. The taxon list is covered in great detail in the [Assessing Taxonomy](https://github.com/dportik/SuperCRUNCH/wiki/3:-Assessing-Taxonomy) section, whereas the locus search terms are covered on this page. Recommendations for best practices to find loci are provided here, and complete instructions for parsing loci using the `Parse_Loci.py` module can also be found here.

---------------

## Obtaining Loci Search Terms <a name="OLST"></a>


SuperCRUNCH requires a list of loci and associated search terms to initially identify the contents of sequence records. For each locus included in the list, SuperCRUNCH will search for associated gene abbreviation and description in the sequence record. The choice of loci to include will inherently be group-specific, and surveys of phylogenetic and phylogeographic papers may help to identify an appropriate marker set. There is no limit to the number of loci, and SuperCRUNCH can also be used to search for large genomic data sets available on the NCBI nucleotide database, such as those obtained through sequence capture experiments (UCEs, anchored enrichment, etc.). For detailed instructions on searching for UCEs, see the section below.

The format of the locus text file involves three tab-delimited columns. 

+ Column One: The first column contains the locus name that will be used to label output files. It must not contain any spaces or special characters (including underscores and dashes), and should be kept short and simple. 

+ Column Two: The second column contains the known abbreviation(s) for the gene or marker. Abbreviations should not include any spaces, but can contain numbers and other characters (like dashes). The second column can contain multiple abbreviations, which should be separated by a semi-colon, with no extra spaces between abbreviations. 

+ Column Three: The third column contains a longer label of the gene or marker, such as its full name or description. This third column can also contain multiple search entries, which also should be separated by a semi-colon with no extra spaces between label entries. Because of the way searching works, the locus description terms should not contain any of the following characters: `,`, `;`, `:`, `(`, or `)`. 

The abbreviations and labels are not case-specific, as they are converted to uppercase during actual searches, along with the description lines of the sequences. 

The success of finding loci depends on defining appropriate locus abbreviations and labels. Examples of how searches operate can be found below, which should help guide how to select good search terms. For any locus, it is a good idea to search for the locus on  on GenBank and examine several records to identify the common ways it is labeled.

Here is an example of the formatting for a locus file containing three genes to search for:

```
Label	Abbreviation	Description
CMOS	CMOS;C-MOS	oocyte maturation factor
EXPH5	EXPH5	exophilin;exophilin 5;exophilin-5;exophilin protein 5
PTPN	PTPN;PTPN12	protein tyrosine phosphatase;tyrosine phosphatase non-receptor type 12
```

In this example:
+ CMOS contains two abbreviations and one description search term. 
+ EXPH5 contains one abbreviation and four description search terms.
+ PTPN contains two abbreviations and two description search terms. 

The above example is a subset of loci from a locus search terms file I used for squamate reptiles. The complete locus search terms file (`Locus-Search-Terms_Squamate_Markers.txt`) is provided in the example data folder [here](https://github.com/dportik/SuperCRUNCH/tree/master/data/locus-search-terms).

### How do loci searches work?  <a name="HDLSW"></a>

Searches for loci are conducted using the `Parse_Loci.py` module. The sequence records are parsed to obtain metadata that is entered into an SQL database. Among other information, the description line (minus accession and taxon name) is entered as one column in the database. Before it is entered, the description line is converted to uppercase and stripped of the following characters: `,`, `;`, `:`, `(`, and `)`. Here is an example of how the descriptions of four sequence records are transformed before they are entered into the SQL database.

Initial records:
```
>JX969518.1 Phymaturus dorsimaculatus isolate LJAMM-CNP 983 oocyte maturation factor (c-mos) gene, partial cds

>AF154147.1 Sceloporus jarrovii oberon strain 29a 12S ribosomal RNA gene, partial sequence; mitochondrial gene for mitochondrial product

>AM055650.1 Rieppeleon brachyurus mitochondrial partial 12S rRNA gene, specimen voucher MHNG 2624.082

>HF570740.1 Calumma brevicornis partial RAG1 gene for recombination activating protein 1, specimen voucher ZSM:549/2001
```

Transformed description components:
```
ISOLATE LJAMM-CNP 983 OOCYTE MATURATION FACTOR C-MOS GENE PARTIAL CDS 

OBERON STRAIN 29A 12S RIBOSOMAL RNA GENE PARTIAL SEQUENCE MITOCHONDRIAL GENE FOR MITOCHONDRIAL PRODUCT

MITOCHONDRIAL PARTIAL 12S RRNA GENE SPECIMEN VOUCHER MHNG 2624.082 

PARTIAL RAG1 GENE FOR RECOMBINATION ACTIVATING PROTEIN 1 SPECIMEN VOUCHER ZSM549/2001 
```

Note the `,`, `;`, `:`, `(`, and `)` have been removed, and the lines are in uppercase. 

For each locus, a search is conducted for every abbreviation and gene description included. Let's take one gene as an example, and assume this is the contents of the locus file:

```
Label	Abbreviation	Description
CMOS	CMOS;C-MOS	oocyte maturation factor
```

This would result in a search for the following three terms:
`' CMOS '`
`' C-MOS '`
`'OOCYTE MATURATION FACTOR'`

Note that the search terms are also converted to uppercase, and that the abbreviations receive an extra space character on both sides. 

For those familiar with SQL, the actual search query is like so:

`SELECT * FROM records WHERE description LIKE '%term%'"`

In this instance, the term refers to one of the three search terms we found for locus CMOS. The `%` characters allow any characters to be present outside of the term itself. 

For abbreviations, this will allow matches to:

`ANYTHING term ANYTHING` 
 
but not:

`ANYTHINGtermANYTHING`

This is because the abbreviation search terms contain an extra space on either side, and that must also be present in the description for a match to be found. This prevents spurious matches, for example if a word on the description line happens to contain a substring of `cmos` by chance. Because the parentheses are removed from description lines, this allow matches to a gene abbreviation whether or not it was included in parentheses in the original description line. For example, both of these hypothetical records would result in a match for the abbreviation `C-MOS` (but not `CMOS`!):

```
>JX969518.1 Phymaturus dorsimaculatus isolate LJAMM-CNP 983 oocyte maturation factor (c-mos) gene, partial cds
JX969518.1 Phymaturus dorsimaculatus isolate LJAMM-CNP 983 c-mos oocyte maturation factor gene
```

In contrast, for the gene descriptions matches are found for: 

`ANYTHINGgene descriptionANYTHING`

This allows more flexibility. In the following (somewhat unrealistic) scenario, both descriptions would result in a match for the term `oocyte maturation factor`:

```
voucher BYU47312 oocyte maturation factor Mos (C-mos) gene

voucher BYU47312oocyte maturation factorMos (C-mos) gene
```

That is, it doesn't matter what immediately surrounds the search term. Spaces or other characters are both fine, as long as the term is contained somewhere within the larger description line. Given the variation in gene descriptions, this allows more flexibility for the search terms used. To illustrate this point, let's look at one more example for the gene AKAP9. Here are a few of the records:

```
>KJ363550.1 Phrynocephalus interscapularis sogdianus A-kinase anchor protein 9 (AKAP9) gene, partial cds

>KU765336.1 Sceloporus adleri voucher UWBM6608 A kinase anchor protein 9 (akap9) gene, partial cds
```

Notice that some records contain:

 `A-kinase anchor protein 9` 
 
And others contain:

 `A kinase anchor protein 9` 
 
In the above example, the search term `kinase anchor protein 9` would be matched in both cases, so including additional terms like `A-kinase anchor protein 9` and `A kinase anchor protein 9` is unnecessary. 


### How do I know how well my search terms are performing? <a name="HSTP"></a>

Given the variation in gene abbreviations and descriptions, it is best to use a combination of search terms to obtain the best results. I recommend searching for the gene on GenBank and inspecting several records to identify the best set of search terms, and start there. When the `Parse_Loci.py` module is run, the number of record matches for every search term is displayed on-screen. For example:

```

Searching for CMOS:

	683 records found using term: ' CMOS '
	554 records found using term: ' C-MOS '
	1,002 records found using term: 'OOCYTE MATURATION FACTOR'

	1,304 total unique records found for CMOS.
	Writing 1,304 records to CMOS.fasta

	Elapsed time: 0:00:00.347526 (H:M:S).
	
```

This way, you'll know exactly how many records were found for each search term. In this case, 683, 554, and 1,002 records were found using each of the three search terms for CMOS (`' CMOS '`, `' C-MOS '`, and `'OOCYTE MATURATION FACTOR'`). When this record pool was combined and redundant matches removed, it resulted in a total of 1,304 unique records matched. 

The `Parse_Loci.py` module is trivial to run multiple times after the SQL database is constructed from the records. If you think there are some records not being recovered, you can add search terms to a locus and re-run the search. If the total changes, you'll know you recovered additional records or not. If you choose to re-run this step multiple times, just make sure you specify a different output directory each time!


### What's the best strategy for recovering mitochondrial genes? <a name="RMG"></a>

SuperCRUNCH has the ability to slice out sequences from larger records - included whole mitochondrial genomes. If your starting sequence set contains complex mtDNA records (long stretches of mtDNA composed of multiple loci) or whole mitogenomes, you'll want to target these in your searches for any mitochondrial gene. Let's say we want to find all ND2 sequences. 

We can include the following abbreviation:

```
ND2
```

And we can include the following locus description terms:

```
ND2	dehydrogenase subunit 1
mitochondrion complete genome
mitochondrial DNA complete genome
mitochondrion partial genome
```

This will include ND2-specific records as well as larger mtDNA fragments that may contain partial or full ND2 sequence. We can easily extract the ND2 region from all these record types in a downstream step (see [Similarity Searches and Filtering](https://github.com/dportik/SuperCRUNCH/wiki/5:-Similarity-Searches-and-Filtering)).

### How do I search for UCE loci? <a name="SFUL"></a> 

The strategy for obtaining sets of UCE sequences is a little different from the smaller locus sets. To generate a locus search terms file, I retrieved the uce names from the ***uce-5k-probes.fasta*** file located [here](https://github.com/faircloth-lab/uce-probe-sets/tree/master/uce-5k-probe-set). Unfortunately, there does not appear to be a standard naming convention for the UCE loci on GenBank. If the sequences have been properly curated, then the description lines *should* contain the uce name somewhere (uce-10, uce-453, uce-5810, etc). If so, they will be compatible with the the 5k UCE locus search terms file (`Locus-Search-Terms_UCE_5k_set.txt`) I've made available in the data folder [here](https://github.com/dportik/SuperCRUNCH/tree/master/data/locus-search-terms).

Here are partial contents from the UCE locus search term file:

```
uce-5805	uce-5805	xxxxxxxxxxxx
uce-5806	uce-5806	xxxxxxxxxxxx
uce-5808	uce-5808	xxxxxxxxxxxx
uce-5810	uce-5810	xxxxxxxxxxxx
```

Notice that the third column always contains a junk term. Unfortunately, UCE loci have been numbered in a suboptimal way. For example, the label `uce-1` is used instead of `uce-0001`. This causes problems when searching for locus descriptions, because the term `uce-1` is a substring that will be found inside many other uce terms (`uce-10`, `uce-104`, `uce-1638`, etc). Because of this, the locus description search will not work properly, and we have to rely exclusively on the abbreviation to find the correct sequences.


Here are some properly labeled GenBank records for UCE sequences:

```
>KY160876.1 Kaloula kalingensis voucher RMB1887 ultra conserved element locus uce-5806 genomic sequence
ATATTTGTGTTTATTTTCTACTTGTATTAATTGACAACATTTGCCTGTTGGCTCAAGGGAATCAGTGTTC
CCATTTTATGCACTCTATTTTAAAATGCAGACAGTGGTAGAACAGATGTGTTTTTTTTAACCCCATA...

>KY160875.1 Kaloula pulchra voucher KU328278 ultra conserved element locus uce-5806 genomic sequence
ATATTTGTGTTTATTTTCTACTTGTATTAATTGACAACATTTGCCTGTTGGCTTAAGGGAATCATTGTTG
CCATTTTATGCACTCTATTTTAAAATGCATACAGTGGTAGAACAGATGTGTTTTTTTAACCCCATAG...

>KY160874.1 Kaloula picta voucher KU321376 ultra conserved element locus uce-5806 genomic sequence
ATATTTGTGTTTATTTTCTACTTGTATTAATTGACAACATTTGCCTGTTGGCTCAAGGGAATCAGTGTTG
CCATTTTATGCACTCTATTTTAAAATGCAGACAGTGGTAGAACAGATGTGTTTTTTTTAACCCCATA...

>KY160873.1 Kaloula conjuncta negrosensis voucher KU328639 ultra conserved element locus uce-5806 genomic sequence
ATATTTGTGTTTATTTTCTACTTGTATTAATTGACAACATTTGCCTGTTGGCTCAAGGGAATCAGTGTTG
CCATTTTATGCACTCTATTTTAAAATGCAGACAGTGGTAGAACAGATGTGTTTTTTTTAACCCCATA...
```

The locus abbreviation search terms successfully retrieved the corresponding loci in this sequence set. If the sequence records you are working with contain a UCE label that follows `uce-number`, then the 5K UCE search terms file should also work for your dataset.


---------------

## Building Fasta Files for Loci Available <a name="BFF"></a>

---------------

## Parse_Loci.py <a name="PL"></a>



Vouchers:

```
>JX969518.1 Phymaturus dorsimaculatus Voucher_LJAMM-CNP_983 DESCRIPTION isolate ljamm-cnp 983 oocyte maturation factor c-mos gene partial cds 

>AF154147.1 Sceloporus jarrovii Voucher_29A DESCRIPTION oberon strain 29a 12s ribosomal rna gene partial sequence mitochondrial gene for mitochondrial product 

>AM055650.1 Rieppeleon brachyurus Voucher_MHNG_2624.082 DESCRIPTION mitochondrial partial 12s rrna gene specimen voucher mhng 2624.082 

>HF570740.1 Calumma brevicorne Voucher_ZSM549/2001 DESCRIPTION *relabeled* partial rag1 gene for recombination activating protein 1 specimen voucher zsm549/2001 
```

-----------

Last updated: August, 2019

For SuperCRUNCH v1.2
