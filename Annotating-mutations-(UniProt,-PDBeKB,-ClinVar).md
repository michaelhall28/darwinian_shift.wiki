The statistical tests require any information about mutations to be reduced to a simple number.   

For the cases of UniProt, PDBe-KB and ClinVar in particular, there is additional data that may be of interest and that can be viewed using the `annotate_dataframe` function of those lookup classes. 

It is probably best to annotate mutations through a proper service/package designed for this purpose. These functions are still left here in case they are convenient.  

## UniProt annotation

```python
from darwinian_shift import DarwinianShift, UniprotLookup

# Create the UniprotLookup
u = UniprotLookup()

# Load the test data
d = DarwinianShift(
    data='tests/test_data/test_mutation_data.vcf',
    source_genome='GRCh37'
)
# Make a section for NOTCH3. This creates the dataframes of mutations we can annotate
notch3 = d.make_section(gene='NOTCH3')

# Use the UniprotLookup to annotate the observed mutations in NOTCH3. 
# You could also annotate the notch3.null_mutations dataframe
annot_df = u.annotate_dataframe(notch3.observed_mutations, notch3.transcript_id)

# The annot_df has new columns containing the UniProt features
# (you can see which new columns have been added by setting return_feature_columns=True when running u.annotate_dataframe)
cols = ['aachange', 'signal peptide', 'chain', 'topological domain',
       'transmembrane region', 'domain', 'repeat', 'region of interest',
       'compositionally biased region', 'site', 'modified residue',
       'glycosylation site', 'disulfide bond', 'sequence variant', 'strand',
       'helix', 'turn']
annot_df[cols].head()
```
> | aachange   |   signal peptide | chain                                    | topological domain   |   transmembrane region | domain                       | repeat   |   region of interest |   compositionally biased region |   site |   modified residue |   glycosylation site | disulfide bond   |   sequence variant |   strand | helix   |   turn |
> |:-----------|-----------------:|:-----------------------------------------|:---------------------|-----------------------:|:-----------------------------|:---------|---------------------:|--------------------------------:|-------:|-------------------:|---------------------:|:-----------------|-------------------:|---------:|:--------|-------:|
> | G305S      |              nan | Neurogenic locus notch homolog protein 3 | Extracellular        |                    nan | EGF-like 7                   | nan      |                  nan |                             nan |    nan |                nan |                  nan | nan              |                nan |      nan | nan     |    nan |
> | G715V      |              nan | Neurogenic locus notch homolog protein 3 | Extracellular        |                    nan | EGF-like 18                  | nan      |                  nan |                             nan |    nan |                nan |                  nan | nan              |                nan |      nan | nan     |    nan |
> | L682I      |              nan | Neurogenic locus notch homolog protein 3 | Extracellular        |                    nan | EGF-like 17; calcium-binding | nan      |                  nan |                             nan |    nan |                nan |                  nan | nan              |                nan |      nan | nan     |    nan |
> | C1392W     |              nan | Neurogenic locus notch homolog protein 3 | Extracellular        |                    nan | nan                          | LNR 1    |                  nan |                             nan |    nan |                nan |                  nan | TRUE             |                nan |      nan | TRUE    |    nan |
> | G451G      |              nan | Neurogenic locus notch homolog protein 3 | Extracellular        |                    nan | EGF-like 11; calcium-binding | nan      |                  nan |                             nan |    nan |                nan |                  nan | nan              |                nan |      nan | nan     |    nan |


## PDBe-KB annotation
```python
from darwinian_shift import DarwinianShift, PDBeKBLookup

# Create the PDBeKBLookup
pdbe = PDBeKBLookup()

# Load the test data
d = DarwinianShift(
    data='tests/test_data/test_mutation_data.vcf',
    source_genome='GRCh37'
)
# Make a section for NOTCH3. This creates the dataframes of mutations we can annotate
notch3 = d.make_section(gene='NOTCH3')

# Use the PDBeKBLookup to annotate the observed mutations in NOTCH3. 
# You could also annotate the notch3.null_mutations dataframe
annot_df = pdbe.annotate_dataframe(notch3.observed_mutations, notch3.transcript_id)

# The annot_df has new columns containing the PDBeKB annotations
cols = ['aachange', 'Hydrophilic SASA', 'Hydrophobic SASA', 'Total SASA',
       'ASA alone', 'ASA in assembly', '14-3-3-pred', '3Dcomplex', 'canSAR',
       'p2rank', 'NAG', 'GOL', 'ACT', 'EDO', 'CA', 'IG-light kappa chain',
       'IG-heavy chain', 'P31266', 'Q9UM47']
annot_df[cols].head()
```
> | aachange   |   Hydrophilic SASA |   Hydrophobic SASA |   Total SASA |   ASA alone |   ASA in assembly |   14-3-3-pred | 3Dcomplex   | canSAR   | p2rank   | NAG   | GOL   | ACT   | EDO   | CA    | IG-light kappa chain   | IG-heavy chain   | P31266   | Q9UM47   |
> |:-----------|-------------------:|-------------------:|-------------:|------------:|------------------:|--------------:|:------------|:---------|:---------|:------|:------|:------|:------|:------|:-----------------------|:-----------------|:---------|:---------|
> | C1392W     |            30.6776 |           10.362   |      41.0396 |    16.4     |          16.4     |       nan     | False       | False    | False    | False | False | False | False | False | False                  | False            | False    | False    |
> | D1398E     |            16.5034 |           25.4804  |      41.9838 |    62.2667  |          62.2667  |       nan     | False       | False    | False    | False | False | False | False | True  | False                  | True             | False    | False    |
> | C1405F     |            15.9399 |            4.36027 |      20.3002 |     2.63333 |           2.63333 |        -0.079 | False       | False    | False    | False | False | False | False | False | False                  | False            | False    | False    |
> | C1405S     |            15.9399 |            4.36027 |      20.3002 |     2.63333 |           2.63333 |        -0.079 | False       | False    | False    | False | False | False | False | False | False                  | False            | False    | False    |
> | C1405S     |            15.9399 |            4.36027 |      20.3002 |     2.63333 |           2.63333 |        -0.079 | False       | False    | False    | False | False | False | False | False | False                  | False            | False    | False    |


## ClinVar annotation

```python
from darwinian_shift import DarwinianShift, ClinvarLookup

# Create the ClinvarLookup
clin = ClinvarLookup()

# Load the test data
d = DarwinianShift(
    data='tests/test_data/test_mutation_data.vcf',
    source_genome='GRCh37'
)
# Make a section for NOTCH3. This creates the dataframes of mutations we can annotate
notch3 = d.make_section(gene='NOTCH3')

# Use the ClinvarLookup to annotate the observed mutations in NOTCH3. 
# You could also annotate the notch3.null_mutations dataframe
# Here you need to pass the chromosome, not the transcript
annot_df = clin.annotate_dataframe(notch3.observed_mutations, notch3.chrom)

# The annot_df has new columns containing the Clinvar annotations
cols = ['aachange', 'Type', 'Name', 'GeneSymbol', 'ClinicalSignificance',
       'ClinSigSimple', 'Assembly', 'Chromosome', 'Start', 'Stop',
       'ReferenceAllele', 'AlternateAllele', 'ReviewStatus']
annot_df[cols].head()
```
> | aachange   |   Type |   Name |   GeneSymbol |   ClinicalSignificance |   ClinSigSimple |   Assembly |   Chromosome |   Start |   Stop |   ReferenceAllele |   AlternateAllele |   ReviewStatus |
> |:-----------|-------:|-------:|-------------:|-----------------------:|----------------:|-----------:|-------------:|--------:|-------:|------------------:|------------------:|---------------:|
> | G305S      |    nan |    nan |          nan |                    nan |             nan |        nan |          nan |     nan |    nan |               nan |               nan |            nan |
> | G715V      |    nan |    nan |          nan |                    nan |             nan |        nan |          nan |     nan |    nan |               nan |               nan |            nan |
> | L682I      |    nan |    nan |          nan |                    nan |             nan |        nan |          nan |     nan |    nan |               nan |               nan |            nan |
> | C1392W     |    nan |    nan |          nan |                    nan |             nan |        nan |          nan |     nan |    nan |               nan |               nan |            nan |
> | G451G      |    nan |    nan |          nan |                    nan |             nan |        nan |          nan |     nan |    nan |               nan |               nan |            nan |


There are very few ClinVar annotations here. See them by finding where the ClinVar columns are not null. 
```python
annot_df[~pd.isnull(annot_df['GeneSymbol'])][cols]
```
> | aachange   | Type                      | Name                                         | GeneSymbol   | ClinicalSignificance         |   ClinSigSimple | Assembly   |   Chromosome |       Start |        Stop | ReferenceAllele   | AlternateAllele   | ReviewStatus                                         |
> |:-----------|:--------------------------|:---------------------------------------------|:-------------|:-----------------------------|----------------:|:-----------|-------------:|------------:|------------:|:------------------|:------------------|:-----------------------------------------------------|
> | V252M      | single nucleotide variant | NM_000435.3(NOTCH3):c.754G>A (p.Val252Met)   | NOTCH3       | Uncertain significance       |               0 | GRCh37     |           19 | 1.53026e+07 | 1.53026e+07 | C                 | T                 | criteria provided, single submitter                  |
> | R1031C     | single nucleotide variant | NM_000435.3(NOTCH3):c.3091C>T (p.Arg1031Cys) | NOTCH3       | Pathogenic                   |               1 | GRCh37     |           19 | 1.52915e+07 | 1.52915e+07 | G                 | A                 | criteria provided, single submitter                  |
> | C1004Y     | single nucleotide variant | NM_000435.3(NOTCH3):c.3011G>A (p.Cys1004Tyr) | NOTCH3       | Pathogenic                   |               1 | GRCh37     |           19 | 1.52916e+07 | 1.52916e+07 | C                 | T                 | criteria provided, single submitter                  |
> | R427C      | single nucleotide variant | NM_000435.3(NOTCH3):c.1279C>T (p.Arg427Cys)  | NOTCH3       | not provided                 |               0 | GRCh37     |           19 | 1.52999e+07 | 1.52999e+07 | G                 | A                 | no assertion provided                                |
> | C455Y      | single nucleotide variant | NM_000435.3(NOTCH3):c.1364G>A (p.Cys455Tyr)  | NOTCH3       | Pathogenic/Likely pathogenic |               1 | GRCh37     |           19 | 1.52998e+07 | 1.52998e+07 | C                 | T                 | criteria provided, multiple submitters, no conflicts |
> | Y423C      | single nucleotide variant | NM_000435.3(NOTCH3):c.1268A>G (p.Tyr423Cys)  | NOTCH3       | Pathogenic                   |               1 | GRCh37     |           19 | 1.52999e+07 | 1.52999e+07 | T                 | C                 | criteria provided, single submitter                  |
> | R332C      | single nucleotide variant | NM_000435.3(NOTCH3):c.994C>T (p.Arg332Cys)   | NOTCH3       | Pathogenic                   |               1 | GRCh37     |           19 | 1.53023e+07 | 1.53023e+07 | G                 | A                 | criteria provided, single submitter                  |
> | R427C      | single nucleotide variant | NM_000435.3(NOTCH3):c.1279C>T (p.Arg427Cys)  | NOTCH3       | not provided                 |               0 | GRCh37     |           19 | 1.52999e+07 | 1.52999e+07 | G                 | A                 | no assertion provided                                |


***
[Previous](https://github.com/michaelhall28/darwinian_shift/wiki/Aligning-PDB-structures-to-protein-sequence-(with-SIFTS)) | [Next](https://github.com/michaelhall28/darwinian_shift/wiki/Dataset-Comparison)