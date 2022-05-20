If there are multiple genes, transcripts, or sections of genes that you want to analyse, you can run the analysis together and apply multiple test correction to the resultant p-values.   

Here I will use a dataset of mutations from normal human skin from [Fowler et. al. 2021](https://doi.org/10.1158/2159-8290.CD-20-1092) and use phyloP evolutionary conservation to score the mutations.

# Automatically selecting the genes and transcripts  

The default option runs over all genes in the dataset. For each gene, the longest transcript is selected and the rest discarded.  

```python
import pandas as pd
from darwinian_shift import DarwinianShift, BigwigLookup

# Load the mutations
data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', sheet_name='Table S4', skiprows=4)

# Setup the lookup for the phyloP scores 
# The full phyloP data can be downloaded via the UCSC genome broswer
ph = BigwigLookup("hg19.100way.phyloP100way.bw", name='phyloP')

# Setup the project with the data and the lookup
d = DarwinianShift(
    data=data,  
    source_genome='GRCh37',   # Use the GRCh37 reference genome and exon locations. 
    lookup=ph
)

# Run the analysis over all genes in the dataset
d.run_all()

# The statistical results are stored in the results attribute
d.results.head()
```
> | gene   | transcript_id   |   chrom | section_id      |   num_mutations |   observed_median |   observed_mean |   expected_median_glob_k3 |   median_shift_glob_k3 |   expected_mean_glob_k3 |   mean_shift_glob_k3 |   CDF_perm_glob_k3_num_smaller_or_equal |   CDF_perm_glob_k3_num_larger_or_equal |   CDF_perm_glob_k3_pvalue |   CDF_perm_glob_k3_cdf_mean |   CDF_perm_glob_k3_qvalue |
> |:-------|:----------------|--------:|:----------------|----------------:|------------------:|----------------:|--------------------------:|-----------------------:|------------------------:|---------------------:|----------------------------------------:|---------------------------------------:|--------------------------:|----------------------------:|--------------------------:|
> | EPHA2  | ENST00000358432 |       1 | ENST00000358432 |             272 |            2.159  |        3.04721  |                     2.44  |                -0.281  |                3.05421  |          -0.00699965 |                                    4992 |                                   5010 |                0.9983     |                    0.499999 |                0.9983     |
> | ARID1A | ENST00000324856 |       1 | ENST00000324856 |             474 |            4.239  |        4.32004  |                     3.826 |                 0.413  |                4.17302  |           0.147017   |                                    8548 |                                   1454 |                0.290771   |                    0.514216 |                0.513921   |
> | NRAS   | ENST00000369535 |       1 | ENST00000369535 |              34 |            4.944  |        4.84353  |                     6.647 |                -1.703  |                5.20728  |          -0.363751   |                                    3243 |                                   6759 |                0.648535   |                    0.476885 |                0.77061    |
> | NOTCH2 | ENST00000256646 |       1 | ENST00000256646 |            1454 |            7.257  |        5.31418  |                     2.713 |                 4.544  |                3.44138  |           1.8728     |                                   10001 |                                      1 |                0.00019998 |                    0.645904 |                0.00253308 |
> | FLG2   | ENST00000388718 |       1 | ENST00000388718 |            1032 |           -0.2365 |       -0.603751 |                    -0.117 |                -0.1195 |               -0.448018 |          -0.155733   |                                       2 |                                  10000 |                0.00039996 |                    0.46433  |                0.00379962 |

## Using a gene list or transcript list

For more control over the genes or transcripts to run, you can set the `gene_list` or `transcript_list`.   

This also controls the transcripts used to calculate the mutational spectrum. If you want to calculate the mutational spectrum from one set of genes (e.g. the full dataset) but only statistically test a subset of genes, you can to first calculate and store the spectrum, and then used the stored spectrum to analyse the mutations. See the tutorial on mutational spectra for a guide on this. Alternatively, you can define sections for running analysis (see below). 

```python
d = DarwinianShift(
    data=data,  
    source_genome='GRCh37', 
    lookup=ph,
    gene_list=['NOTCH1', 'NOTCH2', 'NOTCH3', 'NOTCH4']  # Just run on the NOTCH genes
)

# Run the analysis over the genes in the gene_list
d.run_all()
d.results
```
> | gene   | transcript_id   |   chrom | section_id      |   num_mutations |   observed_median |   observed_mean |   expected_median_glob_k3 |   median_shift_glob_k3 |   expected_mean_glob_k3 |   mean_shift_glob_k3 |   CDF_perm_glob_k3_num_smaller_or_equal |   CDF_perm_glob_k3_num_larger_or_equal |   CDF_perm_glob_k3_pvalue |   CDF_perm_glob_k3_cdf_mean |   CDF_perm_glob_k3_qvalue |
> |:-------|:----------------|--------:|:----------------|----------------:|------------------:|----------------:|--------------------------:|-----------------------:|------------------------:|---------------------:|----------------------------------------:|---------------------------------------:|--------------------------:|----------------------------:|--------------------------:|
> | NOTCH2 | ENST00000256646 |       1 | ENST00000256646 |            1454 |             7.257 |         5.31418 |                     2.897 |                  4.36  |                 3.55539 |           1.75879    |                                   10001 |                                      1 |                0.00019998 |                    0.637851 |                0.00026664 |
> | NOTCH3 | ENST00000263388 |      19 | ENST00000263388 |             855 |             2.566 |         3.23701 |                     1.9   |                  0.666 |                 2.68255 |           0.554465   |                                   10001 |                                      1 |                0.00019998 |                    0.544608 |                0.00026664 |
> | NOTCH4 | ENST00000375023 |       6 | ENST00000375023 |             515 |             1.286 |         2.12155 |                     1.397 |                 -0.111 |                 2.12282 |          -0.00127542 |                                    4869 |                                   5133 |                0.973703   |                    0.499827 |                0.973703   |
> | NOTCH1 | ENST00000277541 |       9 | ENST00000277541 |            3876 |             6.453 |         5.79067 |                     3.946 |                  2.507 |                 3.90608 |           1.88459    |                                   10001 |                                      1 |                0.00019998 |                    0.645373 |                0.00026664 |  

```python
d = DarwinianShift(
    data=data,  
    source_genome='GRCh37',  
    lookup=ph,
    # Define the transcripts to run on
    transcript_list=['ENST00000256646', 'ENST00000277541', 'ENST00000375023', 'ENST00000263388']  
)

# Run the analysis over the transcripts in the transcript_list
d.run_all()
d.results
```

> | gene   | transcript_id   |   chrom | section_id      |   num_mutations |   observed_median |   observed_mean |   expected_median_glob_k3 |   median_shift_glob_k3 |   expected_mean_glob_k3 |   mean_shift_glob_k3 |   CDF_perm_glob_k3_num_smaller_or_equal |   CDF_perm_glob_k3_num_larger_or_equal |   CDF_perm_glob_k3_pvalue |   CDF_perm_glob_k3_cdf_mean |   CDF_perm_glob_k3_qvalue |
> |:-------|:----------------|--------:|:----------------|----------------:|------------------:|----------------:|--------------------------:|-----------------------:|------------------------:|---------------------:|----------------------------------------:|---------------------------------------:|--------------------------:|----------------------------:|--------------------------:|
> | NOTCH2 | ENST00000256646 |       1 | ENST00000256646 |            1454 |             7.257 |         5.31418 |                     2.897 |                  4.36  |                 3.55539 |           1.75879    |                                   10001 |                                      1 |                0.00019998 |                    0.637851 |                0.00026664 |
> | NOTCH3 | ENST00000263388 |      19 | ENST00000263388 |             855 |             2.566 |         3.23701 |                     1.9   |                  0.666 |                 2.68255 |           0.554465   |                                   10001 |                                      1 |                0.00019998 |                    0.544608 |                0.00026664 |
> | NOTCH4 | ENST00000375023 |       6 | ENST00000375023 |             515 |             1.286 |         2.12155 |                     1.397 |                 -0.111 |                 2.12282 |          -0.00127542 |                                    4945 |                                   5057 |                0.988901   |                    0.499827 |                0.988901   |
> | NOTCH1 | ENST00000277541 |       9 | ENST00000277541 |            3876 |             6.453 |         5.79067 |                     3.946 |                  2.507 |                 3.90608 |           1.88459    |                                   10001 |                                      1 |                0.00019998 |                    0.645373 |                0.00026664 |


## Defining sections

You may want to run analysis on parts of genes, for example the part that is covered by a particular protein structure.  
You can provide a pandas dataframe (or path to a TSV file) of sections to analyse, with each row defining the transcript to analyse, along with any other information required for the analysis.   

```python
sections = pd.DataFrame([
    {'transcript_id': 'ENST00000277541', 'start': 100, 'end': 300}, 
    {'transcript_id': 'ENST00000277541', 'start': 301, 'end': 500}, 
    {'transcript_id': 'ENST00000256646', 'start': 400, 'end': 600}
])

d = DarwinianShift(
    data=data,  
    source_genome='GRCh37',  
    lookup=ph,
    
    sections=sections
)

# Run the analysis over the sections
d.run_all()
d.results
```
> | gene   | transcript_id   |   chrom | section_id              |   num_mutations |   start |   end |   observed_median |   observed_mean |   expected_median_glob_k3 |   median_shift_glob_k3 |   expected_mean_glob_k3 |   mean_shift_glob_k3 |   CDF_perm_glob_k3_num_smaller_or_equal |   CDF_perm_glob_k3_num_larger_or_equal |   CDF_perm_glob_k3_pvalue |   CDF_perm_glob_k3_cdf_mean |   CDF_perm_glob_k3_qvalue |
> |:-------|:----------------|--------:|:------------------------|----------------:|--------:|------:|------------------:|----------------:|--------------------------:|-----------------------:|------------------------:|---------------------:|----------------------------------------:|---------------------------------------:|--------------------------:|----------------------------:|--------------------------:|
> | NOTCH2 | ENST00000256646 |       1 | ENST00000256646:400-600 |             339 |     400 |   600 |             7.487 |         6.54644 |                     4.508 |                  2.979 |                 4.54782 |              1.99862 |                                   10001 |                                      1 |                0.00019998 |                    0.663632 |                0.00019998 |
> | NOTCH1 | ENST00000277541 |       9 | ENST00000277541:100-300 |             291 |     100 |   300 |             5.828 |         5.15126 |                     3.805 |                  2.023 |                 3.60752 |              1.54374 |                                   10001 |                                      1 |                0.00019998 |                    0.624926 |                0.00019998 |
> | NOTCH1 | ENST00000277541 |       9 | ENST00000277541:301-500 |            1892 |     301 |   500 |             7.19  |         6.32529 |                     4.596 |                  2.594 |                 4.30525 |              2.02004 |                                   10001 |                                      1 |                0.00019998 |                    0.671999 |                0.00019998 |

The sections do not alter the mutational spectrum calculations. The spectra are still based on the `gene_list` or `transcript_list` if given, or on all (exonic) mutations in the full data set if not.  

A quick method to calculate the mutational spectra from a particular set of genes or transcripts, and to analyse a different set of transcripts is to provide a gene_list/transcript_list and also define sections that just specify the transcripts to analyse. 

For example, to run analysis on _NOTCH1_ and _NOTCH2_ based on a spectrum calculated from _NOTCH1_, _NOTCH3_, _NOTCH4_ and _TP53_
```python
sections = pd.DataFrame([
    {'transcript_id': 'ENST00000277541'},  # NOTCH1
    {'transcript_id': 'ENST00000256646'}   # NOTCH2
])

d = DarwinianShift(
    data=data,  
    source_genome='GRCh37',  
    lookup=ph,
    
    gene_list=['NOTCH1', 'NOTCH3', 'NOTCH4', 'TP53'],
    sections=sections
)

# Run the analysis over the sections
d.run_all()
d.results
```
 
> | gene   | transcript_id   |   chrom | section_id      |   num_mutations |   observed_median |   observed_mean |   expected_median_glob_k3 |   median_shift_glob_k3 |   expected_mean_glob_k3 |   mean_shift_glob_k3 |   CDF_perm_glob_k3_num_smaller_or_equal |   CDF_perm_glob_k3_num_larger_or_equal |   CDF_perm_glob_k3_pvalue |   CDF_perm_glob_k3_cdf_mean |   CDF_perm_glob_k3_qvalue |
> |:-------|:----------------|--------:|:----------------|----------------:|------------------:|----------------:|--------------------------:|-----------------------:|------------------------:|---------------------:|----------------------------------------:|---------------------------------------:|--------------------------:|----------------------------:|--------------------------:|
> | NOTCH2 | ENST00000256646 |       1 | ENST00000256646 |            1454 |             7.257 |         5.31418 |                     2.868 |                  4.389 |                 3.52569 |              1.78849 |                                   10001 |                                      1 |                0.00019998 |                    0.639664 |                0.00019998 |
> | NOTCH1 | ENST00000277541 |       9 | ENST00000277541 |            3876 |             6.453 |         5.79067 |                     3.888 |                  2.565 |                 3.85152 |              1.93915 |                                   10001 |                                      1 |                0.00019998 |                    0.648381 |                0.00019998 |  


## Plotting results

There are a few plotting functions to help visualise the results and identify outliers.   
These aren't the prettiest plots, but can be helpful for quickly viewing the data. 

First, we'll run the analysis over all genes in the dataset.  
```python
d = DarwinianShift(
    data=data,  
    source_genome='GRCh37', 
    lookup=ph
)
d.run_all()
```

A quick and simple plot is to view the distribution of values for any column in the results dataframe. This simply orders the values from low to high and plots them as markers.  

```python
from darwinian_shift import hide_top_and_right_axes
d.plot_result_distribution('num_mutations')
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169545640-7a429144-e7ee-4c05-b78e-f911d2be7c31.png)


We can also make a volcano plot. This shows a value of the result (such as the mean) on the x-axis and the statistical significance on the y-axis. Any columns from the results table can be used, but it is intended for a q-value on the y-axis and measure of shift from the neutral expectation on the x-axis.  
```python
from darwinian_shift import hide_top_and_right_axes
d.volcano_plot(
    sig_col='CDF_perm_glob_k3_qvalue',   # The q-value of the statistical test
    shift_col='CDF_perm_glob_k3_cdf_mean'  # A measure of shift from the statistical test. 0.5=no change from neutral. 
)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169544617-63781076-4567-4c78-bc26-c40a2ae0583a.png)  
The significant genes are shown in red and labelled. The cutoff for labelling is q=0.05 by default but can be given as an argument to the function.   

You can define the region to highlight genes based on the significance cutoff and the values on the x-axis.  

```python
d.volcano_plot(
    sig_col='CDF_perm_glob_k3_qvalue', 
    shift_col='CDF_perm_glob_k3_cdf_mean', 

    # Only highlight results with q<0.01 and x-values less than 0.45 or more than 0.55
    qcutoff=0.01, 
    shift_cutoff_low=0.45, 
    shift_cutoff_high=0.55
)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169549381-5780ef98-2019-4bf5-b81d-e1f7e7b0ed32.png)  


For cases where there are multiple sections per gene, a volcano plot can be run that uses different colours for different genes.   

```python
# Define a set of sections
sections = pd.DataFrame([
    # Some sections in NOTCH1
    {'transcript_id': 'ENST00000277541', 'start': 100, 'end': 300}, 
    {'transcript_id': 'ENST00000277541', 'start': 301, 'end': 500},
    {'transcript_id': 'ENST00000277541', 'start': 501, 'end': 700},
    {'transcript_id': 'ENST00000277541', 'start': 701, 'end': 1000},
    
    # Some sections in NSD1
    {'transcript_id': 'ENST00000439151', 'start': 100, 'end': 1000},
    {'transcript_id': 'ENST00000439151', 'start': 400, 'end': 1800},
    {'transcript_id': 'ENST00000439151', 'start': 100, 'end': 2700},
    
    # And some sections in other genes
    {'transcript_id': 'ENST00000358432', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000388718', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000261769', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000371953', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000343455', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000263967', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000369535', 'start': 100, 'end': 600},
    {'transcript_id': 'ENST00000256078', 'start': 100, 'end': 600},
]
)
# Run the analysis on those sections
d = DarwinianShift(
    data=data,  
    source_genome='GRCh37', 
    lookup=ph, 
    sections=sections
)
d.run_all()

# And plot the results. 
# Highlight those sections from NOTCH1 and NSD1 in different colours
d.volcano_plot_colour_by_gene(
    sig_col='CDF_perm_glob_k3_qvalue', 
    shift_col='CDF_perm_glob_k3_cdf_mean',
    genes=['NOTCH1', 'NSD1'], 
    show_labels=False
)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169561218-c4894ecb-b05d-49a8-92b6-c3e20d02a3c8.png)  
