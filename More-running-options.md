# Setting options for a whole project

When setting up an analysis of a dataset, as well as defining the mutation data and the genome reference, you can also specify many options that will apply to all of the genes or regions analysed. Some of these options can be overwritten for analysing individual genes/regions (see below).   

Here is an example to demonstrate a few of the options:   
```python
from darwinian_shift import DarwinianShift, BigwigLookup
from darwinian_shift import CDFMonteCarloTest, CDFZTest, BinomTest
from darwinian_shift import GlobalKmerSpectrum, TranscriptKmerSpectrum, EvenMutationalSpectrum

d = DarwinianShift(
    # The basic options as before
    data="tests/test_data/test_mutation_data.tsv",
    source_genome='GRCh37',
    lookup=BigwigLookup("tests/lookup_tests/phylop_bw_section.bw",  name='phyloP'),
    
    # A list of the statistical tests to be run can be given, see the statistical tests tutorial
    statistics=[CDFMonteCarloTest(), CDFZTest(), BinomTest()],
    
    # MutationalSpectrum options, see the mutational spectra tutorial
    spectra=[GlobalKmerSpectrum(), TranscriptKmerSpectrum(k=1), EvenMutationalSpectrum()],  
    
    # Options for defining the genes/transcripts to be run. See the 'Analysing multiple genes' tutorial
    gene_list=None,  
    transcript_list=None,
    
    # If not using the transcript_list, use_longest_transcript_only determines whether to run for all 
    # transcripts in each gene, or just the longest one. 
    # Warning, if running more than one transcript per gene, mutations may be double counted in the mutational spectrum
    # In that case, spectra can be precalculated with use_longest_transcript_only=True (the mutational spectra tutorial)
    use_longest_transcript_only=True,
    
    # Can remove duplicate mutations (same chromosome, position, reference base and mutated base)
    deduplicate=False,

    # Options to exclude certain mutations from all tests. 
    # These will exclude from the tests, not the mutational spectrum.
    # Will exclude those mutations from both the null model and the observed data for the tests. 
    excluded_positions={'19': [15296298, 15299825]},  # dict, key=chrom, val=positions. E.g. {'1': [1, 2, 3]}
    included_mutation_types=['missense', 'synonymous'],   # E.g. "synonymous", "missense", "nonsense". Can be string or list
    
    verbose=True   # Will print out a bit more information as it runs.  
)
```
These options will apply to the analysis of all genes when running `d.run_all`, or when running `d.run_gene`, `d.run_transcript` or `d.run_section` without overwriting the options.  

For a more comprehensive description of the options available, and to see the default values for each parameter, see the docstring and code for the `DarwinianShift.__init__` function.   


# Setting options for an individual analysis 
If you want to try multiple analyses of the same gene/region of a gene it is usually easier to alter them for an individual analysis rather than reload an entire dataset into a new DarwinianShift with different options.  

There are three very similar functions for running analysis of an individual gene or region of a gene.  

## DarwinianShift.run_gene

This takes a gene name and runs the analysis.  
Many of the options set for the project can be overwritten here, including the statistical tests, the spectra to use, and the lookup for scoring the mutations.  

```python
from darwinian_shift import ProDyLookup, MonteCarloTest
import numpy as np

notch3 = d.run_gene('NOTCH3', 
                    # Define new statistics to run
                    statistics=[CDFZTest(), MonteCarloTest(stat_function=np.median)],
                    # Only run on missense mutations
                    included_mutation_types='missense',
                    # Only use the second spectrum from the project
                    spectra=d.spectra[1], 
                    # Use a new lookup class 
                    lookup=ProDyLookup(
                                 metric='sq_flucts_ANM',
                                 pdb_directory="tests/test_data/",
                                 sifts_directory="tests/test_data/"
                             ),
                   'pdb_id':'4ZLP', 'pdb_chain':'A'   # Any attributes needed for the lookup can be added
                   )
```

## DarwinianShift.run_transcript

A very similar function to `DarwinianShift.run_gene`. This takes an Ensembl transcript id instead of a gene name, but is otherwise the same.  

## DarwinianShift.run_section

This is the function that is called by `run_gene`, `run_transcript` and `run_all` to run the statistical analysis. It can be called directly if that is more convenient for the use case.  
  
The required argument is either an instance of a Section class, or a dictionary/pandas Series with all of the required information for running the analysis. At minimum this is a gene name or transcript id.   

For example:
```python
from darwinian_shift import StructureDistanceLookup
# Use a dictionary to define the analysis to run
notch3_section_dict = {
        # The gene name or transcript id is required
        # 'gene': 'NOTCH3', 
        'transcript_id': 'ENST00000263388',
     
        # Can name the section 
        'section_id': 'notch3_sectionA',

        # Can define the start and end residues of the analysed region
        'start': 1378,
        'end': 1640,

        # Can define the pdb id and chain for structural analysis
        'pdb_id':'4ZLP', 'pdb_chain':'A',

        # Can define the mutation types to include or exclude
        'included_mutation_types':'missense',
        # excluded_mutation_types=['synonymous', 'nonsense'],

        # Can include or exclude certain residues from the analysis
        'excluded_residues': [1400, 1401, 1408, 1409],
        # included_residues = [...],

        # the lookup to use can be defined and can be different from the project lookup
        'lookup': StructureDistanceLookup(pdb_directory='tests/test_data/', 
                                          sifts_directory='tests/test_data/'),
     
        # Any additional attributes can be added that are required for the lookup
        'target_selection' :"protein and segid A and resid 1531 1532"
}

# Then run analysis on that section
notch3_section = d.run_section(notch3_section_dict)
```

All of the keys in the section dictionary can be used as keyword arguments for `run_gene` and `run_transcript` and vice versa.   

***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Analysing-multiple-genes) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Lookup-Classes)