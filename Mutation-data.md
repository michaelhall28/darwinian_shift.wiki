The analysis only works on single nucleotide substitutions.  
Any other mutations in the input data, e.g. indels or multinucleotide substitutions, will be ignored.   

# Input formats

There are three accepted formats for the input mutation data:
- a path to a tab-separated file with one line per mutation
- a path to a vcf file or a vcf.gz file
- a pandas dataframe with one row per mutation

The dataframe or the tab-separated file must contain the columns "chr", "pos", "ref" and "mut". Any other columns will be kept (and could be used by a lookup function).   

Once loaded, the mutation data is stored in a dataframe as the `DarwinianShift.data` attribute. 

## TSV file

```python
from darwinian_shift import DarwinianShift
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.tsv", 
    source_genome='GRCh37',
)
d.data.head()
```
> |    | sampleID   |   chr |      pos | ref   | mut   |
> |---:|:-----------|------:|---------:|:------|:------|
> |  0 | PD30272ac  |    19 | 15302358 | C     | T     |
> |  1 | PD30272ae  |    19 | 15296298 | C     | A     |
> |  2 | PD30272ah  |    19 | 15296398 | G     | T     |
> |  3 | PD30272aj  |    19 | 15288563 | G     | C     |
> |  4 | PD30272aw  |    19 | 15299825 | G     | A     |

## VCF file

```python
from darwinian_shift import DarwinianShift
d = DarwinianShift(
    data="tests/test_data/test_mutation_data.vcf", 
    source_genome='GRCh37',
)
d.data.head()
```
> |    |   chr |      pos | ref   | mut   |
> |---:|------:|---------:|:------|:------|
> |  0 |    19 | 15302358 | C     | T     |
> |  1 |    19 | 15296298 | C     | A     |
> |  2 |    19 | 15296398 | G     | T     |
> |  3 |    19 | 15288563 | G     | C     |
> |  4 |    19 | 15299825 | G     | A     |

## Pandas DataFrame

```python
from darwinian_shift import DarwinianShift
import pandas as pd

mutations = pd.read_csv("tests/test_data/test_mutation_data.tsv", sep="\t")
d = DarwinianShift(
    data=mutations, 
    source_genome='GRCh37',
)
d.data.head()
```
> |    | sampleID   |   chr |      pos | ref   | mut   |
> |---:|:-----------|------:|---------:|:------|:------|
> |  0 | PD30272ac  |    19 | 15302358 | C     | T     |
> |  1 | PD30272ae  |    19 | 15296298 | C     | A     |
> |  2 | PD30272ah  |    19 | 15296398 | G     | T     |
> |  3 | PD30272aj  |    19 | 15288563 | G     | C     |
> |  4 | PD30272aw  |    19 | 15299825 | G     | A     |


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Basic-usage) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Plotting-results-from-a-single-analysis)