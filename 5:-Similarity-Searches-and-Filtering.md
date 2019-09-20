Currently in revision for v1.2, check back soon!

# Similarity Searches and Filtering

+ [Overview](#O)
+ [Filtering 'Simple' Sequence Records](#FSSR)
    + [Cluster_Blast_Extract.py](#CBE)
+ [Filtering 'Complex' Sequence Records](#FCSR)
    + [Reference_Blast_Extract.py](#RBE)
+ [Identifying 'Contaminated' Sequences](#ICS)
    + [Contamination_Filter.py](#CF)

---------------

## **Overview** <a name="O"></a>

There are two main methods in SuperCRUNCH that can be used to filter sequences by similarity in the locus-specific fasta files. The use of each method depends on the type of sequence records you are working with, which can be broadly classified as *'simple'* or *'complex'* records. The *'simple'* records generally contain a single gene region, with minor length variation. This can be due to the fact that the same primers or probes were used to generate the sequences. In contrast, the *'complex'* records generally contain multiple gene regions (e.g., long mtDNA fragments or whole mitogenomes) and high sequence length heterogeneity. These records often contain a portion of the target region, but can also contain plenty of non-target sequence. Both of the similarity filtering methods rely on using BLASTn to perform searches, which are used to extract homologous sequences and remove non-target sequences. For more information on how the similarity filtering works, please see the relevant sections below.

In addition to filtering by similarity, an optional filter is available to identify and remove 'contaminated' sequences. This step requires a user-supplied set of sequences that represent the source of 'contamination'. For example, amphibian mtDNA sequences can be screened against human mtDNA sequences to make sure they are actually amphibian. Any set of reference sequences can be used, and the context depends on what the contamination source is expected to be. For more details on this step, please see the relevant section below.

After filtering is complete, the resulting fasta files can then be used for the Sequence Selection stage. 

---------------

## Filtering *'Simple'* Sequence Records <a name="FSSR"></a>

The *'simple'* sequence records generally contain a single gene region, with minor length variation. Similarity searches are performed using BLASTn, which requires a set of reference sequences. Because of the nature of *'simple'* records (one gene, minor length variation), the reference sequences can be selected automatically from the set of records for a given gene. This is accomplished by initially clustering the sequences by similarity, and then designating the largest cluster as the reference sequence set. All starting sequences (including those in the reference set) are then BLASTed to the reference sequences (excluding self-hits) to identify homologous regions. If necessary, sequences are trimmed to remove any non-target sequence from the record. Likewise, any records that fail to produce significant BLAST scores are simply discarded. This is all performed using the `Cluster_Blast_Extract.py` module.

The automatic selection of reference sequences in `Cluster_Blast_Extract.py` is an important feature, as it allows thousands of loci to be filtered with limited guidance. For example, it can be used to filter sequence capture data (including UCEs), in which specific regions have been targeted for each locus. This approach also works well for traditional Sanger sequenced loci, such as commonly used nuclear genes. It is important to highlight that the success of `Cluster_Blast_Extract.py` relies on a majority of the sequence records being *'simple'* records (same gene region, minor length variation). If a majority of the records are *'complex'*, or a particular locus has a strong mix of *'simple'* and *'complex'* records, you should not use this method - see the [Filtering *'Complex'* Sequence Records](#FCSR) section instead.

---------------

## Cluster_Blast_Extract.py <a name="CBE"></a>

---------------

## Filtering *'Complex'* Sequence Records <a name="FCSR"></a>

the *'complex'* records generally contain multiple gene regions (e.g., long mtDNA fragments or whole mitogenomes) and high sequence length heterogeneity. These records will contain the target region, but also plenty of non-target sequence. Similarity searches are performed using BLASTn, which requires a set of reference sequences. Because of the nature of *'complex'* records, selecting references automatically from the set of starting sequences is unreliable. Instead, the best approach is to provide high quality reference sequences for the target region for the gene of interest. All starting sequences are then BLASTed to the reference sequences (excluding self-hits, if present) to identify homologous regions. If necessary, sequences are trimmed to remove any non-target sequence from the record. Likewise, any records that fail to produce significant BLAST scores are simply discarded. This is all performed using the `Reference_Blast_Extract.py` module. 

The `Reference_Blast_Extract.py` module requires more input than the `Cluster_Blast_Extract.py` module, as reference sequences must be supplied by the user. However, this offers extremely fine-control over the filtering stage and outcome. For example, by supplying a reference sequence set for a particular mtDNA gene, that target region can be extracted from a set of records including partial sequences for that gene, long mtDNA fragments, and entire mitogenomes. There are also several reference sequence sets available in the Data folder [here](https://github.com/dportik/SuperCRUNCH/tree/master/data/reference-sequence-sets). Many of these were created by extracting the annotated regions of the mitogenomes using Geneious, and a similar approach can be taken for your organism of interest.


---------------

## Reference_Blast_Extract.py <a name="RBE"></a>

---------------

## Identifying 'Contaminated' Sequences <a name="ICS"></a>

---------------

## Contamination_Filter.py <a name="CF"></a>


-----------

Last updated: September, 2019

For SuperCRUNCH v1.2
