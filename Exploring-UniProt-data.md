The `uniprot_exploration` function tests enrichment of mutations in the dataset in protein features described in UniProt.  
It can be useful as a quick exploration of a dataset and may identify interesting areas worth investigating in more detail.   
Because it is a fishing exercise, the p-values of the results (from binomial tests) are multiple-test corrected.

The simplest way to run it is to first load a dataset into a `DarwinianShift` class, and then pass that to the `uniprot_exploration` function. 

```python
from darwinian_shift import DarwinianShift, uniprot_exploration

# Setup a project with the dataset
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37',
)

# Then pass this to the uniprot_exploration function, along with a list of genes
results = uniprot_exploration(genes=['KEAP1', 'NOTCH3', 'AKT2'], ds_object=d)
```
![image](https://user-images.githubusercontent.com/22741246/170265735-3759d8b9-b2c1-43ac-84cf-96ceeb6863e1.png)  
![image](https://user-images.githubusercontent.com/22741246/170265762-8026c6c7-972c-45e2-949f-b7611c09859d.png)  
![image](https://user-images.githubusercontent.com/22741246/170265778-bcdf8ddc-0855-4de0-b689-4bbb1d600476.png)  

A plot is produced for each of the genes showing the expected and observed mutation counts in each of the features annotated in UniProt. The features will vary from gene to gene depending on the UniProt information available.  


The output of the function is a dataframe with containing the expected and observed mutation counts along with p-values and multiple-test corrected q-values for each feature in each gene. 
```python
results
```
> | gene   |   active site_expected |   active site_observed |   active site_pvalue |   active site_qvalue |   binding site_expected |   binding site_observed |   binding site_pvalue |   binding site_qvalue |   chain_expected |   chain_observed |   chain_pvalue |   chain_qvalue |   compositionally biased region_expected |   compositionally biased region_observed |   compositionally biased region_pvalue |   compositionally biased region_qvalue |   cross-link_expected |   cross-link_observed |   cross-link_pvalue |   cross-link_qvalue |   disulfide bond_expected |   disulfide bond_observed |   disulfide bond_pvalue |   disulfide bond_qvalue |   domain_expected |   domain_observed |   domain_pvalue |   domain_qvalue |   glycosylation site_expected |   glycosylation site_observed |   glycosylation site_pvalue |   glycosylation site_qvalue |   helix_expected |   helix_observed |   helix_pvalue |   helix_qvalue |   metal ion-binding site_expected |   metal ion-binding site_observed |   metal ion-binding site_pvalue |   metal ion-binding site_qvalue |   modified residue_expected |   modified residue_observed |   modified residue_pvalue |   modified residue_qvalue |   mutagenesis site_expected |   mutagenesis site_observed |   mutagenesis site_pvalue |   mutagenesis site_qvalue |   nucleotide phosphate-binding region_expected |   nucleotide phosphate-binding region_observed |   nucleotide phosphate-binding region_pvalue |   nucleotide phosphate-binding region_qvalue |   region of interest_expected |   region of interest_observed |   region of interest_pvalue |   region of interest_qvalue |   repeat_expected |   repeat_observed |   repeat_pvalue |   repeat_qvalue |   sequence conflict_expected |   sequence conflict_observed |   sequence conflict_pvalue |   sequence conflict_qvalue |   sequence variant_expected |   sequence variant_observed |   sequence variant_pvalue |   sequence variant_qvalue |   signal peptide_expected |   signal peptide_observed |   signal peptide_pvalue |   signal peptide_qvalue |   site_expected |   site_observed |   site_pvalue |   site_qvalue |   splice variant_expected |   splice variant_observed |   splice variant_pvalue |   splice variant_qvalue |   strand_expected |   strand_observed |   strand_pvalue |   strand_qvalue |   topological domain_expected |   topological domain_observed |   topological domain_pvalue |   topological domain_qvalue |   transmembrane region_expected |   transmembrane region_observed |   transmembrane region_pvalue |   transmembrane region_qvalue |   turn_expected |   turn_observed |   turn_pvalue |   turn_qvalue |
> |:-------|-----------------------:|-----------------------:|---------------------:|---------------------:|------------------------:|------------------------:|----------------------:|----------------------:|-----------------:|-----------------:|---------------:|---------------:|-----------------------------------------:|-----------------------------------------:|---------------------------------------:|---------------------------------------:|----------------------:|----------------------:|--------------------:|--------------------:|--------------------------:|--------------------------:|------------------------:|------------------------:|------------------:|------------------:|----------------:|----------------:|------------------------------:|------------------------------:|----------------------------:|----------------------------:|-----------------:|-----------------:|---------------:|---------------:|----------------------------------:|----------------------------------:|--------------------------------:|--------------------------------:|----------------------------:|----------------------------:|--------------------------:|--------------------------:|----------------------------:|----------------------------:|--------------------------:|--------------------------:|-----------------------------------------------:|-----------------------------------------------:|---------------------------------------------:|---------------------------------------------:|------------------------------:|------------------------------:|----------------------------:|----------------------------:|------------------:|------------------:|----------------:|----------------:|-----------------------------:|-----------------------------:|---------------------------:|---------------------------:|----------------------------:|----------------------------:|--------------------------:|--------------------------:|--------------------------:|--------------------------:|------------------------:|------------------------:|----------------:|----------------:|--------------:|--------------:|--------------------------:|--------------------------:|------------------------:|------------------------:|------------------:|------------------:|----------------:|----------------:|------------------------------:|------------------------------:|----------------------------:|----------------------------:|--------------------------------:|--------------------------------:|------------------------------:|------------------------------:|----------------:|----------------:|--------------:|--------------:|
> | KEAP1  |            nan         |                    nan |                  nan |                  nan |                 nan     |                     nan |                   nan |                   nan |          15.9861 |               16 |       1        |       1        |                                nan       |                                      nan |                          nan           |                          nan           |             0.0599517 |                     1 |            0.058296 |            0.285003 |                nan        |                       nan |           nan           |           nan           |           4.49199 |                 3 |       0.580245  |        1        |                   nan         |                           nan |                         nan |                         nan |          2.11882 |                3 |    0.460395    |    0.920789    |                       nan         |                               nan |                             nan |                             nan |                    0.315585 |                           0 |                         1 |                         1 |                   0.613001  |                           2 |                  0.123597 |                   0.45319 |                                     nan        |                                            nan |                                          nan |                                          nan |                      nan      |                           nan |               nan           |               nan           |           7.29627 |                10 |     0.212522    |     0.623399    |                    0.0282561 |                            0 |                          1 |                          1 |                    0.035921 |                           0 |                         1 |                         1 |                 nan       |                       nan |             nan         |              nan        |        0.175891 |               0 |       1       |      1        |                nan        |                       nan |              nan        |                     nan |           4.15873 |                 6 |        0.390207 |        0.903637 |                       nan     |                           nan |                 nan         |                  nan        |                       nan       |                             nan |                    nan        |                    nan        |        0.555184 |               1 |    0.431665   |     0.920789  |
> | NOTCH3 |            nan         |                    nan |                  nan |                  nan |                 nan     |                     nan |                   nan |                   nan |         288.032  |              292 |       0.141218 |       0.477968 |                                  9.84131 |                                        0 |                            0.000112077 |                            0.000986276 |           nan         |                   nan |          nan        |          nan        |                 36.1526   |                        70 |             5.76353e-08 |             1.26798e-06 |         166.468   |               182 |       0.0683644 |        0.300804 |                     0.468768  |                             0 |                           1 |                           1 |         11.1257  |               31 |    3.70973e-07 |    5.44093e-06 |                       nan         |                               nan |                             nan |                             nan |                    0.193501 |                           0 |                         1 |                         1 |                 nan         |                         nan |                nan        |                 nan       |                                     nan        |                                            nan |                                          nan |                                          nan |                       29.0382 |                             0 |                 9.24535e-14 |                 4.06795e-12 |          35.3697  |                66 |     5.59803e-07 |     6.15784e-06 |                  nan         |                          nan |                        nan |                        nan |                    4.4482   |                           4 |                         1 |                         1 |                   5.89083 |                         1 |               0.0349549 |                0.192252 |        0.488837 |               1 |       0.38691 |      0.903637 |                nan        |                       nan |              nan        |                     nan |           6.83248 |                11 |        0.116808 |        0.45319  |                       285.611 |                           292 |                   0.0206451 |                    0.129769 |                         2.42096 |                               0 |                      0.185634 |                      0.583421 |        3.88902  |              11 |    0.00212243 |     0.0155645 |
> | AKT2   |              0.0664087 |                      0 |                    1 |                    1 |                   0.145 |                       0 |                     1 |                     1 |          12.9846 |               13 |       1        |       1        |                                nan       |                                      nan |                          nan           |                          nan           |           nan         |                   nan |          nan        |          nan        |                  0.151654 |                         0 |             1           |             1           |          11.8118  |                11 |       0.336204  |        0.903637 |                     0.0554095 |                             0 |                           1 |                           1 |          3.56662 |                2 |    0.534935    |    1           |                         0.0388282 |                                 0 |                               1 |                               1 |                    0.192554 |                           0 |                         1 |                         1 |                   0.0472463 |                           0 |                  1        |                   1       |                                       0.200565 |                                              0 |                                            1 |                                            1 |                      nan      |                           nan |               nan           |               nan           |         nan       |               nan |   nan           |   nan           |                    0.175006  |                            0 |                          1 |                          1 |                    0.013638 |                           0 |                         1 |                         1 |                 nan       |                       nan |             nan         |              nan        |      nan        |             nan |     nan       |    nan        |                  0.938877 |                         0 |                0.618107 |                       1 |           3.61221 |                 5 |        0.368046 |        0.903637 |                       nan     |                           nan |                 nan         |                  nan        |                       nan       |                             nan |                    nan        |                    nan        |        0.581479 |               1 |    0.448374   |     0.920789  |  


You can look for the any significant results that might be worth further investigation
```python
# Select the multiple test corrected q-value columns
qvalue_columns  = [c for c in results.columns if 'qvalue' in c]
results[qvalue_columns]
```
> | gene   |   active site_qvalue |   binding site_qvalue |   chain_qvalue |   compositionally biased region_qvalue |   cross-link_qvalue |   disulfide bond_qvalue |   domain_qvalue |   glycosylation site_qvalue |   helix_qvalue |   metal ion-binding site_qvalue |   modified residue_qvalue |   mutagenesis site_qvalue |   nucleotide phosphate-binding region_qvalue |   region of interest_qvalue |   repeat_qvalue |   sequence conflict_qvalue |   sequence variant_qvalue |   signal peptide_qvalue |   site_qvalue |   splice variant_qvalue |   strand_qvalue |   topological domain_qvalue |   transmembrane region_qvalue |   turn_qvalue |
> |:-------|---------------------:|----------------------:|---------------:|---------------------------------------:|--------------------:|------------------------:|----------------:|----------------------------:|---------------:|--------------------------------:|--------------------------:|--------------------------:|---------------------------------------------:|----------------------------:|----------------:|---------------------------:|--------------------------:|------------------------:|--------------:|------------------------:|----------------:|----------------------------:|------------------------------:|--------------:|
> | KEAP1  |                  nan |                   nan |       1        |                          nan           |            0.285003 |           nan           |        1        |                         nan |    0.920789    |                             nan |                         1 |                   0.45319 |                                          nan |               nan           |     0.623399    |                          1 |                         1 |              nan        |      1        |                     nan |        0.903637 |                  nan        |                    nan        |     0.920789  |
> | NOTCH3 |                  nan |                   nan |       0.477968 |                            0.000986276 |          nan        |             1.26798e-06 |        0.300804 |                           1 |    5.44093e-06 |                             nan |                         1 |                 nan       |                                          nan |                 4.06795e-12 |     6.15784e-06 |                        nan |                         1 |                0.192252 |      0.903637 |                     nan |        0.45319  |                    0.129769 |                      0.583421 |     0.0155645 |
> | AKT2   |                    1 |                     1 |       1        |                          nan           |          nan        |             1           |        0.903637 |                           1 |    1           |                               1 |                         1 |                   1       |                                            1 |               nan           |   nan           |                          1 |                         1 |              nan        |    nan        |                       1 |        0.903637 |                  nan        |                    nan        |     0.920789  |  

There is very significant selection of mutations on disulfide bonds in _NOTCH3_. Can look at all disulfide bond columns:

```python
results[[c for c in results.columns if 'disulfide' in c]]
```
> | gene   |   disulfide bond_expected |   disulfide bond_observed |   disulfide bond_pvalue |   disulfide bond_qvalue |
> |:-------|--------------------------:|--------------------------:|------------------------:|------------------------:|
> | KEAP1  |                nan        |                       nan |           nan           |           nan           |
> | NOTCH3 |                 36.1526   |                        70 |             5.76353e-08 |             1.26798e-06 |
> | AKT2   |                  0.151654 |                         0 |             1           |             1           |

We can see there are almost double the expected number of mutations affecting disulfide bonds in _NOTCH3_.   


***


There are many options for running the `uniprot_exploration` function. 

```python
uniprot_exploration?
```
> ```
> Signature:
> uniprot_exploration(
>     genes=None,
>     transcripts=None,
>     sections=None,
>     ds_object=None,
>     data=None,
>     exon_file=None,
>     fasta_file=None,
>     spectrum=None,
>     output_plot_file_name_template=None,
>     plot=True,
>     **uniprot_kargs,
> )
> Docstring:
> Tests for enrichment or depletion of mutations in uniprot features.
> Uses the UniprotLookup class for the annotating of mutations - the options for defining uniprot feature categories
> are therefore the same as for the UniprotLookup class.
> 
> :param genes: Gene (string) or list of genes to run the analysis on.
> :param transcripts:  Alternative to using 'genes', a transcript or list of transcript ids to run the analysis on.
> :param sections: Alternative to using 'genes' or 'transcripts', provide a list of dictionaries defining the sections
> to run analysis on.
> :param ds_object: A DarwinianShift object with the data to analyse. Alternatively, can provide paths to the data,
> exon_file and fasta_file and a new DarwinianShift object will be made.
> :param data: A path to file of mutations or a dataframe containing the mutational data.
> Not required if the ds_object is given.
> :param exon_file: A path to the exon locations file. Not required if the ds_object is given.
> :param fasta_file: A path to the reference genome. Not required if the ds_object is given.
> :param spectrum: A path to the spectrum to use for analysis. If not given, will use the first spectrum in the
> DarwinianShift object used.
> :param output_plot_file_name_template: Name for the output plots. The name of the region analysed will be added with
> .format.
> :param plot: If True, will plot the expected and observed mutation counts for each category.
> :param uniprot_kwargs: Any arguments to pass to the UniprotLookup
> :return: A dataframe of the statistical results. Includes q-values from multiple test correction.
> ```


See also the options for the `UniprotLookup` class, which is used internally in the `uniprot_exploration` function and can be passed arguments using `uniprot_kwargs`. This can be used to define the features to be tested and the mapping of Ensembl transcript ids to UniProt accessions.  


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Exploring-PDBe-KB-data)