![SuperCrunch Logo](https://github.com/dportik/SuperCRUNCH/blob/master/docs/SuperCRUNCH_Logo.png)

---------------

# Analysis Overview

**SuperCRUNCH** is a python toolkit for extracting, filtering, and manipulating nucleotide data. It is modular in design, and there are many ways to perform analyses to meet specific research goals. This page provides an overview of the major topics involved in a full **SuperCRUNCH** analysis. Complete instructions for performing each step are provided in the individual wiki pages for each topic. These can be reached by clicking on the relevant link below or to the right on the wiki toolbar. The topics and scripts are listed in the approximate order in which they should be used. Besides using the wiki pages, helpful information can always be displayed for all scripts on the command line by running them using only the -h flag. 

### [Starting Materials](https://github.com/dportik/SuperCRUNCH/wiki/2:-Starting-Materials)

+ Obtaining Sequence Data
    + Remove_Duplicate_Accessions.py
+ Obtaining Taxon Names Lists
    + Getting Taxa From Fasta Files
+ Obtaining Loci Search Terms
    + Searching for UCE loci

### [Taxon Filtering and Locus Extraction](https://github.com/dportik/SuperCRUNCH/wiki/3:-Taxon-Filtering-and-Locus-Extraction)

+ Taxa_Assessment.py
+ Rename_Merge.py
+ Parse_Loci.py

### [Orthology Filtering](https://github.com/dportik/SuperCRUNCH/wiki/4:-Orthology-Filtering)

+ Cluster_Blast_Extract.py
+ Reference_Blast_Extract.py
+ Contamination_Filter.py

### [Sequence Quality Filtering and Selection](https://github.com/dportik/SuperCRUNCH/wiki/5:-Sequence-Quality-Filtering-and-Selection)

+ Filter_Seqs_and_Species.py
+ Make_Acc_Table.py
+ Infer_Supermatrix_Combinations.py

### [Sequence Alignment](https://github.com/dportik/SuperCRUNCH/wiki/6:-Sequence-Alignment)

+ Adjust_Direction.py
+ Coding_Translation_Tests.py
+ Align.py

### [Post-Alignment Tasks](https://github.com/dportik/SuperCRUNCH/wiki/7:-Post-Alignment-Tasks)

+ Relabel_Fasta.py
+ Trim_Alignments.py
+ Fasta_Convert.py
+ Concatenation.py

A typical **SuperCRUNCH** run includes executing a majority of these steps. However, this workflow is extremely flexible and can be tailored to achieve a variety of goals.

