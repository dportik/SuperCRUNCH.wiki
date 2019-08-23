Currently in revision for v1.2, check back soon!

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

## **Overview** <a name="TFLE"></a>

This section deals with the first filtering steps, which include screening sequence records for taxon names and locus identity. To run these steps in **SuperCRUNCH**, you will need to provide a fasta file of downloaded nucleotide sequence records, a file containing a list of taxa, and a file containing a list of loci and associated search terms. Information on obtaining these files is provided in the section above. The `Taxa_Assessment.py` and `Rename_Merge.py` scripts are optional, but highly recommended. `Taxa_Assessment.py` identifies all valid and invalid taxon names contained within the starting fasta file. `Rename_Merge.py` is an optional data cleaning step that can be used to replace invalid taxon names with updated valid names for corresponding  sequence records. This relabeling step allows these records to pass the taxonomy filter in `Parse_Loci.py`, rather than be discarded. The original or updated fasta file is processed using `Parse_Loci.py`. For each locus included, a fasta file is produced. These fasta files contain records with valid taxon names that matched one or more of the search terms for the locus.

---------------

## Creating a Taxon List <a name="CTL"></a>

---------------

## Getting a Taxon List Directly from Fasta Files <a name="GTL"></a>

---------------

## Fasta_Get_Taxa.py <a name="FGT"></a>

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
