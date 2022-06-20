# Darwinian Shift

## About
Statistical testing of (somatic) evolutionary selection of quantifiable features of somatic mutations. Test whether mutations with certain  features, such as high ∆∆G values or proximity to key protein sites, are significantly enriched or depleted in a data set compared to a model of neutral somatic evolution. 

The testing framework is designed to be flexible, with a variety of metrics for scoring mutations and a range of statistical tests available. Additional scores or statistical tests can also be created and run through the same framework.  

## Installation
To install, clone the git repository  
```
$ git clone https://github.com/michaelhall28/darwinian_shift
```

Use conda to install the dependencies, activate the environment and run Root to compile the code for comparing datasets  
```
$ cd darwinian_shift  
$ conda env create -f environment.yml  
$ conda activate dsenv  
$ root -b -l -q darwinian_shift/dataset_comparison/root/homtests.C+
```

Then either install the code:  
```
$ pip install .
```  
Or add the repository to your PYTHONPATH.  

#### Issues with ROOT on MacOS
There have been some problems getting ROOT to install and run using Conda with more recent versions of MacOS/Xcode. See [this thread](https://root-forum.cern.ch/t/conda-root-and-macos-12/48626) as an example.  

If you do not need the functions for dataset comparison (which is likely), you can delete the `  - root=6.24.6` line from environment.yml before running `conda env create -f environment.yml` and then don't run `root -b -l -q darwinian_shift/dataset_comparison/root/homtests.C+`.  

If you do need the dataset comparison functions, you may need to find alternative methods to install ROOT. Try searching the forums at [root-forum.cern.ch] for possible solutions.  
It may be that by the time you are reading this, there is an updated version of ROOT available through Conda, in which case try updating the ROOT version in environment.yml. 

### Installing with fewer dependencies

To install only a minimal set of dependencies, run:  
```
$ git clone https://github.com/michaelhall28/darwinian_shift  
$ cd darwinian_shift  
$ conda env create -f environment_minimal.yml  
$ conda activate dsenv_minimal  
$ pip install .
```

However, not all functions will work with this environment.  

Functionality which requires the additional packages included in environment.yml:
- BigWigLookup:
  - Can score mutations using a BigWig file, e.g. Phylop conservation scores.
  - requires installation of pyBigWig
- StructuralDistanceLookup
  - Scores mutations based on distances between atoms in PDB files
  - requires installation of MDAnalysis
- ProDyLookup
  - Various options to score mutations based on protein structural dynamics
  - requires installation of ProDy
- FreeSASALookup
  - Scores mutations based on solvent accessible surface area
  - requires installation of FreeSASA
- Comparison of mutation distributions between data sets
  - Requires the installation of ROOT and compiling of ROOT code

### Reference data
To run an analysis you need a bgzip compressed genome fasta file (.fa.gz) with a faidx index and a table of exon locations.  
For human GRCh38 or GRCh37 or mouse GRCm38, the required reference files can be downloaded from release 0.0.1 of this repository.  
These need to be unzipped in the darwinian_shift/reference_data directory.  

You can download the reference files for a particular species from ensembl, e.g.
```
from darwinian_shift import download_reference_data_from_latest_ensembl
download_reference_data_from_latest_ensembl('homo_sapiens')
```

Individual reference fasta files and exon files can also be specified.  
See [Reference data](https://github.com/michaelhall28/darwinian_shift/wiki/Reference-data) for more details.  


## Tips/Notes

There are various tutorials available in this wiki.  

If you are running analysis repeatedly on the same dataset, [saving the mutational spectrum for reuse](https://github.com/michaelhall28/darwinian_shift/wiki/Mutational-spectra#saving-and-loading-mutational-spectra) could save you a lot of computation time.  

Have a look at the existing [lookup classes](https://github.com/michaelhall28/darwinian_shift/tree/master/darwinian_shift/lookup_classes) to see the types of analysis that are available and find examples that can be adapted for any other metrics you want to analyse.  

The UniProt update in May 2022 altered their ID mapping (which was used to convert Ensembl transcript IDs to UniProt accessions). If you want to use the `UniProtLookup` or `PDBeKBLookup` classes or the `uniprot_exploration` or `pdbe_kb_exploration` functions, make sure you have the latest code from the repository (30/05/22 or later).   


***

[Next](https://github.com/michaelhall28/darwinian_shift/wiki/Basic-usage)