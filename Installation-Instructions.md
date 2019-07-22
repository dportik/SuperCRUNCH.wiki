## Installing Dependencies

**SuperCRUNCH** requires several external dependencies for full functionality, including:

+ [Biopython](https://biopython.org/)
+ [NCBI-BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE_TYPE=BlastDocs&DOC_TYPE=Download)
+ [CD-HIT-EST](http://weizhongli-lab.org/cd-hit/)
+ [MAFFT](https://mafft.cbrc.jp/alignment/software/)
+ [Muscle](https://www.drive5.com/muscle/)
+ [Clustal-O](http://www.clustal.org/omega/)
+ [MACSE](https://bioweb.supagro.inra.fr/macse/)
+ [trimAl](http://trimal.cgenomics.org/)

### ***Python Packages***

**SuperCRUNCH** is written in Python (for 2.7 and 3.7). It requires having the numpy, sqlite3 and [Biopython]((https://biopython.org/)) python packages installed. Numpy is a package for scientific computing, and it is generally included with the Python library in newer platforms. Numpy can also be installed as part of the SciPy package collection and instructions for doing so can be found [here](http://www.numpy.org/). The sqlite3 package is generally shipped with most versions of Python, and is used to conduct SQL tasks. Biopython is used to read and write sequence data files and perform various functions. It does not come standard with Python, and must be installed. Biopython can be installed using pip or installed from source, and instructions for doing so can be found [here](https://biopython.org/wiki/Download). **SuperCRUNCH** has been tested for BioPython v1.7.2 and 1.7.3.

### ***External Dependencies***

**SuperCRUNCH** also relies on several additional programs, including [NCBI-BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE_TYPE=BlastDocs&DOC_TYPE=Download) (specifically the *blastn* and *makeblastdb* programs), [CD-HIT-EST](http://weizhongli-lab.org/cd-hit/), [MAFFT](https://mafft.cbrc.jp/alignment/software/), [Muscle](https://www.drive5.com/muscle/), [Clustal-O](http://www.clustal.org/omega/), [MACSE](https://bioweb.supagro.inra.fr/macse/) (v2), and [trimAl](http://trimal.cgenomics.org/). Download and installation instructions can be found using the above links for each program. With the exception of MACSE, which is a jar file (java executable), all other programs need to be in PATH to work properly for **SuperCRUNCH**. This can be accomplished by putting all the executables in a directory and setting it in PATH (quick guide [here](http://osxdaily.com/2014/08/14/add-new-path-to-path-command-line/)). 

**NOTE:** I encountered problems when I installed the openmp version of cd-hit-est from source, which is used for automated clustering in *Cluster_Blast_Extract.py*. The clusters created were inconsistent and I could not replicate results across identical runs. This issue was resolved using the regular version of cd-hit-est, which was compiled using 'make openmp=no'. If you install from source I *strongly* recommend doing the same.

After installation, please check to make sure that the relevant executables are in PATH (type their name on the command line and they should run) and that they have the following names which are case-sensitive (if not, relabel them accordingly). That is, you should be able to type the name in italics on the command line and this action should run the corresponding program. Running the -h option for each program should also reveal the version number.

+ **NCBI-BLAST+**: *blastn*, *makeblastdb*, tested for version 2.7.1+
+ **CD-HIT-EST**: *cd-hit-est*, tested for version 4.7 (non-openmp)
+ **MAFFT**: *mafft*, tested for version 7.407
+ **Muscle**: *muscle*, tested for version 3.8.31
+ **Clustal-O**: *clustalo*, tested for version 1.2.3
+ **trimAl**: *trimal*, tested for version 1.4.22

For example, try running:
```
user$ blastn -h
user$ makeblastdb -h
user$ cd-hit-est -h
user$ mafft -h
user$ muscle -h
user$ clustalo -h
user$ trimal -h
```

After each of the above commands, the program should run and display the help menu.

You can test that Biopython is installed correctly by first opening python on the command line, and then importing Biopython (the package is called Bio):
```
user$ python
Python 2.7.15 (default, Nov 27 2018, 21:24:58) 
[GCC 4.2.1 Compatible Apple LLVM 10.0.0 (clang-1000.11.45.5)] on darwin
Type "help", "copyright", "credits" or "license" for more information.
>>> import Bio
>>>
>>> quit()
```

If Biopython is installed correctly, nothing obvious will happen on the screen. If it is not installed correctly, you will see an error:

```
>>> import Bio
Traceback (most recent call last):
  File "<stdin>", line 1, in <module>
ImportError: No module named Bio
```

The same check can be performed for the Python packages numpy and sqlite3, just to make sure:

```
$ python
Python 3.7.3 (default, Jun 19 2019, 07:38:49) 
[Clang 10.0.1 (clang-1001.0.46.4)] on darwin
Type "help", "copyright", "credits" or "license" for more information.
>>> import numpy
>>> import sqlite3
>>> 
```

If these checks are passed then everything should run properly. 

### ***Module Dependencies List***

For quick reference, here is a list of the currently available **SuperCRUNCH** modules and their dependencies:

+ **Adjust_Direction.py**: 
    + *biopython*
    + *mafft*
+ **Align.py**: 
    + *biopython* 
    + *mafft* 
    + *muscle* 
    + *clustalo* 
    + *macse*
+ **Cluster_Blast_Extract.py**: 
    + *biopython* 
    + *cd-hit-est* 
    + *blastn* 
    + *makeblastdb*
+ **Coding_Translation_Tests.py**: 
    + *biopython*
+ **Concatenation.py**: 
    + **None!**
+ **Contamination_Filter.py**: 
    + *biopython* 
    + *blastn* 
    + *makeblastdb*
+ **Fasta_Convert.py**: 
    + *Biopython*
+ **Fasta_Filter_by_Min_Seqs.py**
    + **None!**
+ **Fasta_Get_Taxa.py**: 
    + **None!**
+ **Fasta_Relabel_Seqs.py**: 
    + **None!**
+ **Filter_Seqs_and_Species.py**: 
    + *biopython*
    + *sqlite3*
+ **Infer_Supermatrix_Combinations.py**: 
    + **None!**
+ **Make_Acc_Table.py**: 
    + **None!**
+ **Parse_Loci.py**: 
    + *biopython* 
    + *numpy*
    + *sqlite3*
+ **Reference_Blast_Extract.py**: 
    + *biopython* 
    + *blastn* 
    + *makeblastdb*
+ **Remove_Duplicate_Accessions.py**: 
    + *biopython*
+ **Rename_Merge.py**: 
    + *biopython* 
    + *numpy*
+ **Seq_Length_Heterogeneity.py**: 
    + *numpy*
+ **Taxa_Assessment.py**: 
    + *biopython* 
    + *numpy*
    + *sqlite3*
+ **Trim_Alignments_Custom.py**: 
    + *biopython* 
    + *trimal*
+ **Trim_Alignments_Trimal.py**: 
    + *biopython* 
    + *trimal*

-----------
 
*Last updated: July 2019*