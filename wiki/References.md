# References

The standards zpx follows, the data it is built on and checked with, and the tools it is compared with.

## Citing zpx

Cite the repository and the version you used, which `zpx --version` prints. The repository's `CITATION.cff` has the details in a form reference managers read.

## Standards and data

**Atomic masses.** Every mass in zpx is summed from elemental compositions using the AME2020 atomic mass evaluation.

- Wang M, Huang WJ, Kondev FG, Audi G, Naimi S. The AME 2020 atomic mass evaluation (II). Tables, graphs and references. *Chinese Physics C* 45, 030003 (2021). doi:10.1088/1674-1137/abddaf

**Modifications.** The modification table is compiled from Unimod, the snapshot of 2026-02-17, and is distributed under Unimod's Design Science License.

- Creasy DM, Cottrell JS. Unimod: Protein modifications for mass spectrometry. *Proteomics* 4, 1534-1536 (2004). doi:10.1002/pmic.200300744

**Peptidoform notation.** Modifications are declared and written in ProForma 2.1, the HUPO Proteomics Standards Initiative's notation. The paper below introduced version 2.0, which 2.1 extends.

- LeDuc RD, et al. Proteomics Standards Initiative's ProForma 2.0: unifying the encoding of proteoforms and peptidoforms. *Journal of Proteome Research* 21, 1189-1195 (2022). doi:10.1021/acs.jproteome.1c00771

**Protein sequences.** The proteomes zpx is checked and timed on are the UniProt reference proteomes of human (UP000005640) and mouse (UP000000589), and UniProtKB/Swiss-Prot, all release 2026_03.

- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53, D609-D617 (2025). doi:10.1093/nar/gkae1010

## Enzyme rules

Each profile in the catalog names the source its rule comes from, and `zpx rules --explain NAME` prints them. The sources are:

- **Expasy PeptideCutter**, for the cleavage rules of trypsin and many other proteases. Gasteiger E, et al. Protein identification and analysis tools on the ExPASy server. In: *The Proteomics Protocols Handbook*, Humana Press, 571-607 (2005). doi:10.1385/1-59259-890-0:571
- **Pyteomics**, whose `expasy_rules` and `psims_rules` tables express those rules and the PSI-MS enzyme names.
- **OpenMS**, whose `Enzymes.xml` defines its enzymes.
- **cleaver**, the Bioconductor package by Sebastian Gibb that implements the Expasy rules in R.

## Decoys and error estimation

- Elias JE, Gygi SP. Target-decoy search strategy for increased confidence in large-scale protein identifications by mass spectrometry. *Nature Methods* 4, 207-214 (2007). doi:10.1038/nmeth1019
- Wright JC, Choudhary JS. DecoyPyrat: fast non-redundant hybrid decoy sequence generation for large scale proteomics. *Journal of Proteomics and Bioinformatics* 9(6) (2016). doi:10.4172/jpb.1000404

## Tools zpx is compared with

Sage, OpenMS, pyOpenMS, Pyteomics, seqkit, and DecoyPyrat are compared with zpx on whole proteomes, each under the setting that reproduces its own rule ([Comparing with other tools](Comparing-with-Other-Tools)). AlphaBase, RPG, and Crux are screened on one smaller input. cleaver is compared rule against rule.

| Tool        | Version       | Used for                                    |
| ----------- | ------------- | ------------------------------------------- |
| Sage        | 0.15.0-beta.2 | digestion, the search space                 |
| OpenMS      | 3.6.0         | digestion, decoys, database facts           |
| pyOpenMS    | 3.6.0         | digestion, decoys, peptidoforms and masses  |
| Pyteomics   | 5.0.2         | digestion, decoys, database facts, rules    |
| AlphaBase   | 1.10.2        | digestion, screened                         |
| RPG         | 2.0.5         | digestion, screened                         |
| Crux        | 4.3.2         | the search space, screened                  |
| seqkit      | 2.14.0        | database facts                              |
| DecoyPyrat  | 1.0.1         | reverse-switch decoys                       |
| cleaver     | 1.50.0        | enzyme rules                                |

- Lazear MR. Sage: an open-source tool for fast proteomics searching and quantification at scale. *Journal of Proteome Research* 22, 3652-3659 (2023). doi:10.1021/acs.jproteome.3c00486
- Röst HL, et al. OpenMS: a flexible open-source software platform for mass spectrometry data analysis. *Nature Methods* 13, 741-748 (2016). doi:10.1038/nmeth.3959
- Röst HL, Schmitt U, Aebersold R, Malmström L. pyOpenMS: a Python-based interface to the OpenMS mass-spectrometry algorithm library. *Proteomics* 14, 74-77 (2014). doi:10.1002/pmic.201300246
- Goloborodko AA, et al. Pyteomics: a Python framework for exploratory data analysis and rapid software prototyping in proteomics. *Journal of the American Society for Mass Spectrometry* 24, 301-304 (2013). doi:10.1007/s13361-012-0516-6
- Levitsky LI, et al. Pyteomics 4.0: five years of development of a Python proteomics framework. *Journal of Proteome Research* 18, 709-714 (2019). doi:10.1021/acs.jproteome.8b00717
- McIlwain S, et al. Crux: rapid open source protein tandem mass spectrometry analysis. *Journal of Proteome Research* 13, 4488-4491 (2014). doi:10.1021/pr500741y
- Shen W, Le S, Li Y, Hu F. SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLoS ONE* 11, e0163962 (2016). doi:10.1371/journal.pone.0163962
- Maillet N. Rapid Peptides Generator: fast and efficient in silico protein digestion. *NAR Genomics and Bioinformatics* 2, lqz004 (2020). doi:10.1093/nargab/lqz004

## How the comparisons are made

The benchmark suites in the repository install each tool at the version above, check its output against zpx's, and then time both. Their reports, `bench/*/README.md`, hold the settings, the row counts, and every named difference.
