![SuperCrunch Logo](https://github.com/dportik/SuperCRUNCH/blob/master/docs/SuperCRUNCH_Logo.png)

---------------

# Analysis Overview

**SuperCRUNCH** is a python toolkit for extracting, filtering, and manipulating nucleotide data. It is modular in design, and there are many ways to perform analyses to meet specific research goals. This page provides an overview of the major topics involved in a full **SuperCRUNCH** analysis, recommendations for performing analyses, and example workflows. Below, a summary of the main topics and scripts is provided in the approximate order in which they would be used. Complete instructions for performing each step are provided in the individual wiki pages for each topic. These can be reached by clicking on the relevant link below or to the right on the wiki toolbar. **Helpful information can always be displayed on the command line by running any script using the -h flag.** 

### [Starting Materials](https://github.com/dportik/SuperCRUNCH/wiki/2:-Starting-Materials)

+ Obtaining Sequence Data
    + Using Custom Sequences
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

## Analysis Recommendations

There are many ways to perform analyses using SuperCRUNCH, and you may find yourself using all the modules or perhaps just one. Regardless of your purpose for using SuperCRUNCH, there are a few helpful suggestions to keep in mind when running your analyses:

+ **Organization.** Consider how you will organize your starting input files, and how you will manage files generated across steps. 
+ **File Management.** It is good practice to run a module, identify the key output files, and then move or copy/paste these files into a new directory before running any following steps. Numbering the new directories is a good way to keep track of the progression of your analysis, similar to what is illustrated in the OSF [example analyses](https://osf.io/bpt94/). For some modules you are required to specify the output directory, but for other modules the output directories are written automatically. Make sure you look at the summary of outputs  provided in the detailed wiki instructions for each module. 
+ **Input File Formats and Example Files.** If you are not planning on using the full pipeline, please pay careful attention to how you format your input files and also how you name them. Refer to the detailed wiki instructions for each module. For examples of various files, see the [example data folder](https://github.com/dportik/SuperCRUNCH/tree/master/data). The OSF [example analyses](https://osf.io/bpt94/) will have all the input and output files from every step of the analysis, and can be referred to for examples of all types of input files.
+ **Run Errors.** If a module crashes or ends with an error, you should delete any intermediate/output files created before attempting to run the module again. By default, SuperCRUNCH will append to files rather than overwrite them, which can introduce unwanted errors in the output if a script is run repeatedly.

## Example Workflows