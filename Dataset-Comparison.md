Comparing selection in the same genes between datasets is tricky. Many factors can alter the apparent selection, such as the sequencing depth, the size of the tissue sample, or the mutational spectrum. This repository contains some initial attempts to compare datasets while accounting for the mutational spectrum. It cannot account for the other factors.    

I have not tested thoroughly that these statistical tests are correct, such as testing if they produce p-values below 0.05 5% of the time for the null hypothesis (no difference between datasets), whether the tests are valid for discrete distributions, what kind of changes between datasets that the tests have the power to detect. So it is not known yet whether the tests can reliably identify actual, useful biological differences between datasets.  

 \* **Any results should be interpreted very cautiously.** * 


It may not be worth the complication of these statistical tests, given that 
- comparison between datasets is difficult for reasons beyond the statistics
- the mutational spectrum is not a brilliant predictor of the real mutation rate of each mutation
- for most real cases I have looked at, the mutational spectrum does not strongly influence the results. 
- I wouldn't necessarily trust a conclusion based on a single statistical test anyway, so hopefully whatever results you have would be supported by other evidence

It may therefore be preferable to first check that the expected distribution/counts of mutations are not very different between the datasets and then just use a standard (unweighted) statistical test for the comparison. 

Despite all of the warnings, the code is available for you to use and experiment with, and maybe turn into some proper methods for dataset comparison. It may also be useful to compare to any simpler statistical tests and confirm that the results from the two methods are consistent (i.e. check that included the mutational spectrum doesn't completely change the interpretation of the data).   

***

There are two tests available:
- A weighted Anderson-Darling test for comparing distributions (of mutation locations or scores from a metric) 
- A weighted chi-squared test for comparing the relative mutation counts in two regions 

The weighted Anderson-Darling test and the weighted chi-squared test are wrappers for [ROOT](https://root.cern/) statistical functions. The Anderson-Darling test is based on code from [Trusina et. al.](https://doi.org/10.1088/1742-6596/1525/1/012109) 


## Weighted Anderson-Darling test

This compares the cumulative distributions of mutation locations or mutation scores. It adjusts for the differences caused by the mutational spectrum before making the comparison. 

There are actually three tests available here:
-	Anderson-Darling
-	Kolmogorov-Smirnov
-	Cramér–von Mises

The Anderson-Darling test for found to be the most powerful by [Trusina et. al.](https://doi.org/10.1088/1742-6596/1525/1/012109). 


### Fake example
Here is an example of a fake “gene” that has sections with very different nucleotide makeups. The first section is almost entirely Gs and Ts, the middle is equal proportions of A, C, G and T, and the final section is almost all Cs and As. Some fake mutations for this fake gene are generated at random from two different mutational spectra (the spectra are taken from normal human skin and normal human oesophagus). This produces two different distributions of mutations across the gene:

![image](https://user-images.githubusercontent.com/22741246/172393652-77ef4965-9c46-4895-a521-9e815d620a86.png)
![image](https://user-images.githubusercontent.com/22741246/172393690-91f7f40e-e86f-4374-8564-30534af11c61.png)


A standard (unweighted) Anderson-Darling test directly comparing these distributions is very significant: p=6.5e-6.   

However, weighted Anderson-Darling test weights the mutations by the inverse of the expected mutation rate to counteract the bias coming from the mutational spectra. The adjusted distributions look very similar and are not significantly different (p=0.77):  
![image](https://user-images.githubusercontent.com/22741246/172393862-2e52997b-0724-4e2d-8a98-a9932940b74c.png)
![image](https://user-images.githubusercontent.com/22741246/172393898-1edd30f7-be2c-4d1e-b2a5-d0f9d87b8f93.png)

This is a very extreme example of bias due to the gene sequence and the mutational spectra. In practice, the mutational spectrum may not make much difference and standard, unweighted statistical tests may still work fine.   


### Comparing mutation locations in real data
To show how to run the code, I’ll compare the mutations from [normal human skin](https://aacrjournals.org/cancerdiscovery/article/11/2/340/3261/) and [normal human oesophagus](http://science.sciencemag.org/content/early/2018/10/17/science.aau3879). The mutation data can be downloaded from those papers.

```python
from darwinian_shift import DarwinianShift
from darwinian_shift.dataset_comparison import homtest_sections
import pandas as pd

# Load the datasets. For this example, will only look at missense mutations
skin_project = DarwinianShift(
    data = pd.read_excel('248092_3_supp_6645104_q35h43.xlsx', 
                         sheet_name='Table S4', skiprows=4),
    source_genome='GRCh37', 
    included_mutation_types='missense'
)

oe_project = DarwinianShift(
    data=pd.read_excel('aau3879_TableS2.xlsx',
                       sheet_name='Mutations_collapsed_by_distance', skiprows=17),
    source_genome='GRCh37',
    included_mutation_types='missense'
)

# Lets look at the gene GRIN2A first
# Make a Section for the gene in each project
grin2a_skin = skin_project.make_section(gene='GRIN2A')
grin2a_oe = oe_project.make_section(gene='GRIN2A')

# Then can use the homtest_sections function to compare them
homtest_sections(grin2a_skin, grin2a_oe)
```
> ```
> {'KS': HOMTEST_RESULT(statistic=0.11944796966226301, pvalue=0.9831166450586653),
>  'CVM': HOMTEST_RESULT(statistic=0.03567054576153471, pvalue=0.9540527276160544),
>  'AD': HOMTEST_RESULT(statistic=0.22285688597730852, pvalue=0.9828584952575874)}
> ```
There are three results: 'KS' is the Kolmogorov-Smirnov test, 'CVM' is the Cramer von Mises test, and 'AD' is the Anderson-Darling test. The AD test is apparently the most powerful, but this would likely depend on the distributions being compared.   

The cumulative distributions that are being compared can be plotted using the `cdf_comparison_plot` function
```python
from darwinian_shift.dataset_comparison import cdf_comparison_plot
from darwinian_shift import hide_top_and_right_axes

cdf_comparison_plot(grin2a_skin, grin2a_oe, show_unweighted=False, label1='Skin', label2='Oesophagus')
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/172411517-f43fea1c-8813-4ec1-807f-67ab9bfce949.png)


As an example where there is a difference in the distribution, lets look at _NOTCH3_. 

```python
notch3_skin = skin_project.make_section(gene='NOTCH3')
notch3_oe = oe_project.make_section(gene='NOTCH3')

print(homtest_sections(notch3_skin, notch3_oe))
cdf_comparison_plot(notch3_skin, notch3_oe, show_unweighted=False, label1='Skin', label2='Oesophagus')
hide_top_and_right_axes()
```
> ```
> {'KS': HOMTEST_RESULT(statistic=0.1890410961419866, pvalue=0.007702239007179208),
>  'CVM': HOMTEST_RESULT(statistic=0.9288152400225398, pvalue=0.003617279092386738),
>  'AD': HOMTEST_RESULT(statistic=4.913025213682837, pvalue=0.0031626346146298445)}
> ```

![image](https://user-images.githubusercontent.com/22741246/172411892-d7d38743-0dca-42bc-9920-7178b99f4c51.png)

There is now a significant difference between the datasets. This can also be seen with the sliding window plot:
```
notch3_skin.plot_sliding_window(divide_by_expected_rate=True, window_size=50, show_legend=False)
notch3_oe.plot_sliding_window(ax=plt.gca(), divide_by_expected_rate=True, colours=['C1'], 
                              window_size=50, show_legend=False)
hide_top_and_right_axes()
plt.ylim([0, 6])
```
![image](https://user-images.githubusercontent.com/22741246/172412071-c885c8ce-c750-4c4e-8597-eeeb2f1550f7.png)

There is a much larger peak in the oesophagus data around residue 400 - this is the ligand binding region. 

### Comparing metric scores 
As well as comparing the locations of mutations, we can compare the distribution of metric scores.  
As an example, let's compare the conservation scores of mutants in normal skin and oesophagus in _NOTCH3_.

```python
from darwinian_shift import BigwigLookup
# Load the BigWig file of phyloP2 conservation scores
bw = BigwigLookup("tests/lookup_tests/phylop_bw_section.bw")

# Run analysis of the gene in both datasets using the conservation scores
# This will fill the 'score' column of the mutation dataframes with the conservation scores. 
notch3_skin = skin_project.run_gene(gene='NOTCH3', lookup=bw)
notch3_oe = oe_project.run_gene(gene='NOTCH3', lookup=bw)

# Now you can specify the 'value_col' which is used for the distribution values. 
# The 'position_col' determines the grouping for normalising by the expected mutation rate. 
# The default value is 'residue' and is the same as used when comparing mutation location. 
print(homtest_sections(notch3_skin, notch3_oe, position_col='residue', value_col='score'))

cdf_comparison_plot(notch3_skin, notch3_oe, position_col='residue', value_col='score', 
                    label1='Skin', label2='Oesophagus', show_unweighted=False)
plt.xlabel('Conservation')
hide_top_and_right_axes()
```
> ```
> {'KS': HOMTEST_RESULT(statistic=0.1896260610628902, pvalue=0.007441348670403957),
>  'CVM': HOMTEST_RESULT(statistic=0.912508626007725, pvalue=0.003952522811824233),
>  'AD': HOMTEST_RESULT(statistic=4.358620492828586, pvalue=0.005838625791942498)}
> ```

![image](https://user-images.githubusercontent.com/22741246/172868693-5a44bd4e-768c-426c-ae28-7b6bc7103170.png)

The mutations in the oesophagus are on significantly more conserved bases than the mutations in skin. This is consistent with the results above showing that the mutations in the oesophagus are more concentrated in the ligand-binding region. 

### Notes

By default, the mutations are weighted using the inverse of the expected mutation rate *per codon*. I found weighting by the inverse of the expected mutation rate per nucleotide was too extreme – the occurrence of any mutations with very low expected mutation rates could be enough to strongly distort the distribution and produce a (possibly false) significant result. It is not a great sign of method robustness if changes like this can substantially alter the analysis...

This method was written first for comparing the distribution of mutation locations (residue numbers). The little testing that has been done was using mutation locations. The functions have been adapted to be able to use any column of the dataframe for the values in the distribution (this is likely to be the 'score' column in most useful cases). This has not been tested at all, beyond checking that the functions run and produce an output. 

## Chi-squared test

The Anderson-Darling test compares an entire distribution of continuous values. A weighted chi-squared test is also available if instead you want to compare mutation counts in bins.   

For example, to compare the proportion of mutations in a particular protein domain in two different datasets.  
If the mutational spectrum could be ignored, the data would be a simple contingency table, appropriate for the chi-squared or Fisher exact tests (depending on counts in each bin).  

 
|              |   domain | rest of gene | 
|-------------:|---------:|-------------:|
| Experiment 1 |        A |            B |
| Experiment 2 |        C |            D |

The weighted chi-squared test adjusts the counts and the statistical test to account for the mutational spectrum. Following the same principle as the weighted Anderson-Darling test above, the mutation counts are weighted by the inverse of the expected mutation rate. 

The `chi2_test_window` is set up to compare counts inside and outside of a contiguous section of a gene.  

Here we will use the ligand-binding region (residues 391-467) of NOTCH3 as the example. 

```python
from darwinian_shift.dataset_comparison import chi2_test_window

# Use the projects from above. 
# Make some sections with the mutations from skin and oesophagus in NOTCH3
notch3_skin = skin_project.make_section(gene='NOTCH3')
notch3_oe = oe_project.make_section(gene='NOTCH3')

# Run the test. This counts the number of mutations inside and outside the ligand-binding region
# Verbose=True prints the counts, the chi2 statistic and the degrees of freedom. 
# Verbose=False will just return the p-value
p = chi2_test_window(notch3_skin, notch3_oe, start=391, end=467, verbose=True)
print('p-value=', p)
```
> ```
> Counts1 [501.0, 26.0]
> Counts2 [123.0, 22.0]
> Weighted Counts1 [1702.4967041015625, 126.50956726074219]
> Weighted Counts2 [2811.44287109375, 526.1992797851562]
> chi 5.013175174003324
> ndf 1
> igood 0
> Residuals [ 0.84228338 -2.07454426]
> p-value= 0.02515512901317989
> ```

This test requires at least 10 'effective events' in each bin. If any of the counts are lower than this an error will be raised (you can turn this off if you really want to by setting `allow_low_counts=True`, but the results will not be valid). 

The function `chi2_test_window` calls the more flexible function `chi2_test_sections` to run the test.   
This can run a weighted chi2 test with any number of bins using any of the columns in the mutations dataframes as the value to be binned.  

As an example, we will use phyloP2 conservation scores to bin the mutations. 
```python
from darwinian_shift.dataset_comparison import chi2_test_sections

# Create sections for the skin and oesophagus data for NOTCH3
# with the 'score' column from the bw lookup class (defined in the 'Comparing metric scores' section above) 
notch3_skin = skin_project.run_gene(gene='NOTCH3', lookup=bw)
notch3_oe = oe_project.run_gene(gene='NOTCH3', lookup=bw)

# Split mutations into those with a conservation score below 3 (between -infinity and 3),
# between 3 and 6, and above 6 (between 6 and +infinity)
p = chi2_test_sections(notch3_skin, notch3_oe, bin_boundaries=[-np.inf, 3, 6, np.inf], 
                   value_col='score', verbose=True)
print('p-value =', p)
```
> ```
> Counts1 [206.0, 126.0, 195.0]
> Counts2 [27.0, 22.0, 96.0]
> Weighted Counts1 [617.8431396484375, 389.1934509277344, 821.9695434570312]
> Weighted Counts2 [688.2889404296875, 589.9503173828125, 2059.401611328125]
> chi 9.960371514313353
> ndf 2
> igood 0
> Residuals [ 2.3586537   0.72090126 -1.96911797]
> p-value = 0.006872785769770655
> ```

For any arbitrary categorising of mutations, create a new column in the `null_mutations` and `observed_mutations` dataframes for both Sections, and then pass that new column to the `value_col` argument of the `chi2_test_sections` function. For example, each category could be given an integer value, and the `bin_boundaries` could be placed anywhere between the integers (e.g. `[-np.inf, 0.5, 1.5...]`).  

Say, for some reason, we wanted the very high and the low conservation scores to be in the same bin, and scores between 3 and 6 to be in the other bin. 
```python

# Create a bin_number column that is 1 if the score is between 3 and 6 and 0 otherwise
# The values in the column must be a floats so we convert from the True/False scores.  
notch3_skin.null_mutations['bin_number'] = ((notch3_skin.null_mutations['score'] >= 3) & 
                                            (notch3_skin.null_mutations['score'] <= 6)).astype('float')
notch3_skin.observed_mutations['bin_number'] = ((notch3_skin.observed_mutations['score'] >= 3) & 
                                            (notch3_skin.observed_mutations['score'] <= 6)).astype('float')
notch3_oe.null_mutations['bin_number'] = ((notch3_oe.null_mutations['score'] >= 3) & 
                                            (notch3_oe.null_mutations['score'] <= 6)).astype('float')
notch3_oe.observed_mutations['bin_number'] = ((notch3_oe.observed_mutations['score'] >= 3) & 
                                            (notch3_oe.observed_mutations['score'] <= 6)).astype('float')

# Use the bin_number column as the 'value_col'
p = chi2_test_sections(notch3_skin, notch3_oe, bin_boundaries=[-np.inf, 0.5, np.inf], 
                   value_col='bin_number', verbose=True)
print('p-value =', p)
```
> ```
> Counts1 [400.0, 127.0]
> Counts2 [123.0, 22.0]
> Weighted Counts1 [1437.5181884765625, 391.48809814453125]
> Weighted Counts2 [2747.691650390625, 589.9503173828125]
> chi 0.6904207326611052
> ndf 1
> igood 0
> Residuals [-0.36640339  0.74576758]
> p-value = 0.40602131080936354
> ```


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Annotating-mutations-(UniProt,-PDBeKB,-ClinVar)) 
