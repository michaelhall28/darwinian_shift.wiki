There are a few different statistical tests available to use. You can also write your own if it follows the required input (look at the `__call__` function of the classes at the top of `statistics.py`) and output (a dictionary) of the statistics classes.   

Each test type may suit different data, different lookups, or different questions. There are no internal checks or warnings that the test used is valid, so make sure that your choice of test is appropriate for the data.  

The CDFMonteCarloTest is a test that is robust to outliers and appropriate for many forms of score distributions. It is therefore the default test.  

This page contains a brief guide to each of the tests available, how to use them, and what cases they may be most appropriate for.   

# Statistical tests available

The tests can be roughly split into a few categories. 

**Shift tests**

These test whether the observed distribution of values is higher or lower than the distribution from the null model. The p-values is accompanied by a value indicating the size and direction of the shift compared to the null.  
The choice of test will define what "higher" and "lower" mean. 

- MonteCarloTest
- CDFMonteCarloTest
- CDFZTest

**Categorical tests**

- ChiSquareTest
- BinomTest

**Non-directional difference tests**

This will test is the null and observed distributions are different, but won't say whether the observed distribution is higher or lower than the expected distribution. It may therefore be useful for identifying cases that differ from the null model, but may be less helpful than the shift tests for inferring positive or negative selection of mutation features. 

- KSTest


# MonteCarloTest

This draws values from the null distribution of mutation scores (in proportion to their expected mutation rate according to the mutational spectrum). The `num_draws` parameter will define the minimum p-value that can be calculated. To be able to calculate smaller p-values (which can be very important when using multiple test correction), increase the `num_draws` parameter. This will slow down the calculations. 

If there are N observed mutations in the data to be tested, it draws multiple sets (the number is set by `num_draws`) of N mutations from the null and applies a summary statistic to each set. The distribution of summary statistics is then compared to the summary statistic of the observed data. The summary statistic is anything that can be calculated from an array of N floats.   

Two typical examples of the summary statistic might be the mean and the median.   

Generally, large outlier values may have a big influence on the results using the mean, and the median may not be sensitive if there are many repeated scores.  

Here is a (quite artificial) example with outliers.  
```python
from darwinian_shift import DarwinianShift, FoldXLookup, MonteCarloTest
import numpy as np

# Define the lookup. Here it is FoldX ∆∆G scores. 
f = FoldXLookup(foldx_results_directory="tests/lookup_tests/foldx_data/",
                sifts_directory="tests/test_data/", 
                download_sifts=False)

# Load the data
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv",  
    source_genome='GRCh37', 
    lookup=f
)

# Analyse a small part of NOTCH3. 
# It is deliberately set up so that some outlier values (which are not mutated) have a strong influence
n = d.run_gene('NOTCH3', pdb_id='4zlp', pdb_chain='A', lookup=f, start=1400, end=1430,
               excluded_residues=[1416],
               statistics=[MonteCarloTest(stat_function=np.mean, name='MC_Mean'), 
                           MonteCarloTest(stat_function=np.median, name='MC_Median')])

# Show the values of the mutations (observed and otherwise in the region)
n.plot_scatter(unmutated_marker_size=40, base_marker_size=50)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/169858659-7230c2c6-f1d0-4c90-a15d-3aaf854703d3.png)  

There are four mutations with very high estimated ∆∆G values.    

```python 
# Get the p-values from the two tests
n.get_pvalues()
```
>```
> {'MC_Mean_glob_k3_pvalue': 0.15478452154784522,
>  'MC_Median_glob_k3_pvalue': 0.015398460153984602}
>```
The result using the mean is not significant. The four very high values have a large influence on the distribution of null values. Any random draw from the null which contains one or more of those values will have a high mean value. The median is less influenced by those outliers, and detects that the ∆∆G values of the observed mutations are higher than expected under neutrality, even though they do not contain one of the outlier values.  

This can be seen by looking at the observed mean/median compared to the distribution of means/medians expected under the null model. 
The null distribution is in blue and the observed value is the black vertical line. These plots can be seen by setting `plot=True` in `d.run_gene` (which will also produce a few other plots) or by running `n._run_statistical_tests(plot=True)`  
![image](https://user-images.githubusercontent.com/22741246/169859481-840ed254-e808-4439-9b30-0667d0633f79.png)
![image](https://user-images.githubusercontent.com/22741246/169859506-3c753eb7-c809-4d16-a5ac-afc86dc1855c.png)

The heavy right tail on the null distribution of means is due to the outlier values. Capping those at 20 reduces that tail and a similar p-value to the median result is obtained. 
```python
# Go through a series of steps to score the mutations, change the outlier values, and then run the tests
# These steps (apart from the changing of the outlier values) are done as part of d.run_gene

# Make the section
n = d.make_section(gene='NOTCH3', pdb_id='4zlp', pdb_chain='A', lookup=f, start=1400, end=1430,
               excluded_residues=[1416],
               statistics=[MonteCarloTest(stat_function=np.mean, name='MC_Mean'), 
                           MonteCarloTest(stat_function=np.median, name='MC_Median')])
# Apply the scores to the mutations
n.apply_scores()

# Alter the outlier scores
# Here we don't have to change the observed mutations because none of the outliers occur
n.null_scores[n.null_scores >  20] = 20

# Now we can run the tests
n._run_statistical_tests(plot=True) 
```
![image](https://user-images.githubusercontent.com/22741246/169868448-c1893c6f-292c-4235-ae0a-3f449479fc0b.png)
![image](https://user-images.githubusercontent.com/22741246/169868460-cbb0a6f7-f18f-43eb-98f5-6ff40e5ef011.png)


```python
n.get_pvalues()
```
>```
> {'MC_Mean_glob_k3_pvalue': 0.027597240275972403,
> 'MC_Median_glob_k3_pvalue': 0.015598440155984402}
>```
Now both the mean and median give significant results.  

***

Now a second example, showing that the median can be insensitive to changes in the distribution if there are many repeated values.  

The ligand-binding region of NOTCH3 is the EGF repeats 10 and 11. We can test for enrichment of mutations in these two domains compared to the rest of the protein.  

```python
from darwinian_shift import SequenceDistanceLookup

# Define a lookup. The SequenceDistanceLookup measure the distance from mutations to target residues or nucleotides. 
# Setting boolean=True means it just returns 1 if the mutations are in the target or 0 if not. 
# There are therefore only two possible scores for mutations and there will be many repeated values.  
egf_lookup = SequenceDistanceLookup(
    boolean=True, 
    name='EGF10-11'
)

n = d.run_gene(
    gene='NOTCH3', lookup=egf_lookup,  # Set the new lookup
    target_selection=np.arange(391, 468),  # Define the target as all residues in EGF10-11
    statistics=[MonteCarloTest(stat_function=np.mean, name='MC_Mean'), 
                MonteCarloTest(stat_function=np.median, name='MC_Median')],
    plot=True   # I'm not showing all of the plots output here 
)
```

The test using mean shows that the observed number of mutations in the ligand binding region is much higher than expected - the null distribution shows that between 0% and 8% of mutations would be expected to occur in EGF10-11 (so the mean scores are between 0 and 0.08) but the observed proportion of 12%.   

There is no visible distribution for the median. This is because in every draw from the null there are never enough mutations in the ligand-binding region (with score 1) to increase the median score above 0. The median score for the observed mutations is also 0, so no difference between null model and observed data is detected.  
![image](https://user-images.githubusercontent.com/22741246/169994526-0932ec7d-6dbe-431a-968f-921e31d89451.png)
![image](https://user-images.githubusercontent.com/22741246/169994551-b766fa31-606e-40df-9677-55e1dca53dfd.png)

This is reflected in the p-values:
```python
n.get_pvalues()
```
>```
> {'MC_Mean_glob_k3_pvalue': 0.00019998000199980003,
>  'MC_Median_glob_k3_pvalue': 1}
>```
 
The choice of mean or median should depend on the data and the scoring metric. If there are many repeated values, median may not detect real changes in the distribution. If there are large outlier scores that are unreliable or should not have a large influence, then using the mean  may lead to false positive or false negative results, depending on whether the outlier scores are seen in the observed data.   

CDFMonteCarloTest is designed as an alternative to the MonteCarloTest that is both robust to outlier values and suitable for scores with many repeated values.   

# CDFMonteCarloTest

This is a variation of the MonteCarloTest. Like the MonteCarloTest, the `num_draws` parameter will define the minimum p-value that can be calculated. To be able to calculate smaller p-values (which can be very important when using multiple test correction), increase the `num_draws` parameter. This will slow down the calculations.

Instead of using the raw values, the CDFMonteCarloTest uses the scores after converting to the cumulative distribution of the null distribution and then calculates the sum (equivalent to the mean). This is similar to using the ranks instead of the raw values when using non-parametric tests like Mann-Whitney, except here the expected mutation rate is also considered when calculating the cumulative distribution. It may be that using the sum of ranks directly would work equally well. This has not been tested yet but feel free to have a go!  

All raw scores are therefore converted to a value between 0 and 1 and large rare outliers are given values not too dissimilar from the rest of the scores.  
 
For example, here are the raw FoldX ∆∆G scores used above for the MonteCarloTest examples and the CDF values they are converted to:
![image](https://user-images.githubusercontent.com/22741246/169999673-24dd05a3-6952-4ef3-996e-4960e0c9c3f7.png)

Running that case again, we can compare the results from the MonteCarloTest with mean and median and the CDFMonteCarloTest:
```python
from darwinian_shift import CDFMonteCarloTest

# Same example as before, we just add the CDFMonteCarloTest to the statistics 
n = d.run_gene(
    'NOTCH3', pdb_id='4zlp', pdb_chain='A', lookup=f, start=1400, end=1430,
    excluded_residues=[1416],
    statistics=[MonteCarloTest(stat_function=np.mean, name='MC_Mean'), 
                MonteCarloTest(stat_function=np.median, name='MC_Median'),
               CDFMonteCarloTest()], 
    
    plot=True
)
```

![image](https://user-images.githubusercontent.com/22741246/170000480-776625d1-b508-475d-b5b0-9aeefc99f7d2.png)
![image](https://user-images.githubusercontent.com/22741246/170000504-baef368e-89f7-4a06-816b-45207b8f3b0b.png)
![image](https://user-images.githubusercontent.com/22741246/170000529-d0a39c26-5f70-49ee-8c30-3407a5a005c8.png)

The null distribution from the CDF test does not have the heavy right tail of the mean and is a much smoother distribution than the median.  

```python
n.get_pvalues()
```
> ```
> {'MC_Mean_glob_k3_pvalue': 0.1571842815718428,
> 'MC_Median_glob_k3_pvalue': 0.012798720127987202,
> 'CDF_MC_glob_k3_pvalue': 0.008599140085991401}
>``` 
The CDF test returns a significant p-value in this case.   

We can also repeat the second example from above, the boolean scores of whether a mutation is in the ligand-binding region (EGF10-11) of NOTCH3 or not. 
```python
# Run the same as before, but add the CDFMonteCarloTest
n = d.run_gene(
    gene='NOTCH3', lookup=egf_lookup,  # Set the new lookup
    target_selection=np.arange(391, 468),  # Define the target as all residues in EGF10-11
    statistics=[MonteCarloTest(stat_function=np.mean, name='MC_Mean'), 
                MonteCarloTest(stat_function=np.median, name='MC_Median'), 
               CDFMonteCarloTest()],
    plot=True   # I'm not showing all of the plots output here 
)
```
![image](https://user-images.githubusercontent.com/22741246/170001661-99a88808-ae0b-447c-a2e1-800cae737fa3.png)
![image](https://user-images.githubusercontent.com/22741246/170001688-19b4e503-d631-439f-b198-033cbd930a9a.png)
![image](https://user-images.githubusercontent.com/22741246/170001718-095e1aeb-57db-40e8-84b5-ee90d47cef43.png)

```python
n.get_pvalues()
```
> ```
> {'MC_Mean_glob_k3_pvalue': 0.00019998000199980003,
>  'MC_Median_glob_k3_pvalue': 1,
>  'CDF_MC_glob_k3_pvalue': 0.00019998000199980003}
> ```

The CDF test is able to produce significant p-values for both of these examples, where before the Monte Carlo tests using either mean or the median had difficulties. It is a good all-round test and is therefore the default option.  

# CDFZTest

You may have noticed that in one of the examples above the null distribution of the CDF test looks like a normal distribution:  
![image](https://user-images.githubusercontent.com/22741246/170000529-d0a39c26-5f70-49ee-8c30-3407a5a005c8.png)  

This is because it is the sum of independent random variables, so the central limit theorem says it will tend towards a normal distribution as the number of mutations increases. The CDFZTest uses the normal approximation to the CDFMonteCarloTest. It is both much faster to run and can calculate much smaller p-values than the CDFMonteCarloTest.  

![image](https://user-images.githubusercontent.com/22741246/170008930-0e55ca8a-752d-4827-8570-250a2f719213.png)

However, not all cases will be well approximated by a normal distribution.

```python
# This will have a skewed distribution with a small sample size
# Not good for the normal approximation
n = d.run_gene(
    gene='NOTCH3', lookup=egf_lookup,  # Use the boolean StructuralDistanceLookup
    target_selection=np.arange(390, 392),  # Define a very small target
    start=380, end=430,   # Only use a small region so there is a small sample size
    statistics=[CDFMonteCarloTest(), CDFZTest()],
)
```  

![image](https://user-images.githubusercontent.com/22741246/170009557-b203caa4-ae70-4fb2-8926-5faad37fcedc.png)

It can be a very convenient and fast test, but you must be careful that it is appropriate for the data.  

# Chi Squared Test

For categorical data, you can use a chi-squared test. This splits the scores into bins and compares the expected and observed counts in each bin.  

As a simple example, let's look at the mutation counts in different regions of _NOTCH3_, splitting into the regions before EGF10, EGF10, EGF11 and after EGF11.   

```python
from darwinian_shift import ChiSquareTest

# First define a lookup that scores the mutations based on their residue number
class ResidueLookup:
    def __call__(self, seq_object):
        return seq_object.null_mutations['residue']

res_look = ResidueLookup()

# Then set up a ChiSquareTest that splits NOTCH3 into regions
chi = ChiSquareTest(
    bins=[0, 391, 430, 468, 2322]  # Define the bin boundaries
)

n = d.run_gene(
    gene='NOTCH3', lookup= res_look,  # Set the new lookup
    statistics=chi,  # Use the ChiSquareTest
)

n.get_pvalues()
```
> ```
> {'chi_square_glob_k3_pvalue': 6.542051420220132e-18}
> ```

There is a convenient (but ugly) plot for showing the expected (orange) and observed (blue) counts in each bin. 
```python
n.plot_chi_sq_counts(show_legend=False)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/170014507-d068eb84-4a4b-4cf4-8a85-8162acbcbf3b.png)   

The error bars are 95% confidence intervals calculated using Monte Carlo for the null and bootstrap for the observed counts. 

**Warning**: if the bins you define do not include all mutation scores you may get strange results. 

If you want to use the ChiSquareTest but don't want to define the bins, it can do it for you. The bins will be formed that each have a minimum expected count (by default this is 5) and you can set a maximum number of bins (default is 10). They are made to split the expected distribution roughly evenly across the bins. I don't know what the use case is for this, but it is there if you want it. 

```python
n = d.run_gene(
    gene='NOTCH3', lookup=res_look,
    statistics=ChiSquareTest(max_bins=5)
)
n.plot_chi_sq_counts(show_legend=False)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/170016734-25913ee5-be56-4c0c-b311-aad790ea2c91.png)

# BinomTest

For scores with only two values, you can use this binomial test.  

Using again the example of scoring mutations 1 if they are in EGF10-11 and 0 otherwise:
```python
from darwinian_shift import BinomTest

n = d.run_gene(
    gene='NOTCH3', lookup=egf_lookup,  
    target_selection=np.arange(391, 468),  # Define the target as all residues in EGF10-11
    statistics=BinomTest(),
)

n.get_pvalues()
```
> ```
> {'binom_glob_k3_pvalue': 5.08250387085712e-10}
> ```

There is function for plotting the binomial results. The counts are the number of mutations above the threshold (i.e. with a score of 1 here, which are the mutations in EGF10-11). The error bars are 95% confidence intervals calculated using Monte Carlo for the null and bootstrap for the observed counts. 

```
n.plot_binomial(show_legend=False)
hide_top_and_right_axes()
```
![image](https://user-images.githubusercontent.com/22741246/170018298-0111f3f9-2c9a-4e2a-b13a-3e0a00be5ed0.png)  

The binomial test also produces some additional information with the test:
```
n.get_results_dictionary()
``` 
> ```
> {'gene': 'NOTCH3',
>  'transcript_id': 'ENST00000263388',
>  'chrom': '19',
>  'section_id': 'ENST00000263388',
>  'num_mutations': 294,
>  'observed_median': 0.0,
>  'observed_mean': 0.12244897959183673,
>  'expected_median_glob_k3': 0.0,
>  'median_shift_glob_k3': 0.0,
>  'expected_mean_glob_k3': 0.03707101655253242,
>  'mean_shift_glob_k3': 0.08537796303930431,
>  'binom_glob_k3_pvalue': 5.08250387085712e-10,
>  'binom_glob_k3_expected_proportion': 0.03707101655253242,
>  'binom_glob_k3_observed_proportion': 0.12244897959183673,
>  'binom_glob_k3_expected_count': 10.898878866444532,
>  'binom_glob_k3_observed_count': 36,
>  'binom_glob_k3_threshold': 0.5,
>  'binom_glob_k3_expected_CI_high': 18.0,
>  'binom_glob_k3_expected_CI_low': 5.0,
>  'binom_glob_k3_observed_CI_low': 26.0,
>  'binom_glob_k3_observed_CI_high': 47.0}
> ```
Here, the null model predicts 3.7% of the mutations (10.9 of them) would appear in EGF10-11 by chance, whereas 12% (36) of the observed mutations do.  

If there are scores with two values that are not just 0 and 1, or there is a more continuous set of scores that you want to split into two categories, you can change the splitting threshold with `BinomTest(threshold=your_threshold)`.

# KSTest

There is also a Kolmogorov-Smirnov test. This compares the cumulative distribution of the observed mutation scores to the expected distribution of scores from the null model. 

It may not be appropriate for discrete distributions, and will not tell you whether the observed scores are higher or lower than the expected scores. But it may be useful for finding differences between the null model and observed data. 

```python
from darwinian_shift import KSTest
# Using the FoldX example again. 
n = d.run_gene(
    'NOTCH3', pdb_id='4zlp', pdb_chain='A', lookup=f, start=1400, end=1430,
    excluded_residues=[1416],
    statistics=KSTest()  # Use the KS test
)
n.get_pvalues()
```
> ```
> {'ks_glob_k3_pvalue': 0.0004760061816673066}
> ```


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra)