# References

The standards zpx follows, the data it is built on and checked with, and the tools it is compared with.

## Citing zpx

Cite the repository and the version you used, which `zpx --version` prints. The `CITATION.cff` file at the root of the repository gives the details in a form reference managers read.

## Standards and data

**Atomic masses.** Residue masses, and the masses of modifications given as a formula or by Unimod name, are summed from elemental compositions with the element masses of the AME2020 atomic mass evaluation. A signed mass in a modification declaration, such as `[+15.994915]@M`, is taken as written. [Modifications and masses](Modifications-and-Masses) shows the sum.

- Wang M, Huang WJ, Kondev FG, Audi G, Naimi S. The AME 2020 atomic mass evaluation (II). Tables, graphs and references. *Chinese Physics C* 45, 030003 (2021). doi:10.1088/1674-1137/abddaf

**Modifications.** The Unimod table in `src/unimod.zig` is derived from Unimod, the snapshot of 2026-02-17, and is distributed under Unimod's Design Science License. `NOTICE` says the table is distributed under that license the rest of zpx under Apache-2.0, and the logo files under CC BY-SA 4.0; `DSL.txt` at the root of the repository is the license text.

- Creasy DM, Cottrell JS. Unimod: Protein modifications for mass spectrometry. *Proteomics* 4, 1534-1536 (2004). doi:10.1002/pmic.200300744

**Peptidoform notation.** A peptidoform is one peptide with its modifications written on it. zpx writes them in ProForma 2.1, the HUPO Proteomics Standards Initiative's notation, and [Modifications and masses](Modifications-and-Masses) shows it in use. The paper below introduced version 2.0. The changes from 2.0 to 2.1 are listed in section 4.3 of the 2.1 specification (HUPO PSI, 9 June 2026).

- LeDuc RD, et al. Proteomics Standards Initiative's ProForma 2.0: unifying the encoding of proteoforms and peptidoforms. *Journal of Proteome Research* 21, 1189-1195 (2022). doi:10.1021/acs.jproteome.1c00771

**Protein sequences.** The benchmark reports use UniProt release 2026_03: the reference proteomes of human (UP000005640) and mouse (UP000000589), and UniProtKB/Swiss-Prot. UniProt publishes them under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Unchanged copies are attached to the [zpx 0.3.0 release](https://github.com/eneskemalergin/zpx/releases/tag/v0.3.0), since UniProt archives no reference proteomes.

- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53, D609-D617 (2025). doi:10.1093/nar/gkae1010

**An HLA epitope.** [HLA search spaces](HLA-Spaces) uses influenza A matrix protein 1, UniProt P03485, and its peptide `GILGFVFTL`, residues 58 to 66, epitope 20354 of the Immune Epitope Database. The paper below shows it bound to HLA-A\*02:01 (PDB 1HHI).

- Madden DR, Garboczi DN, Wiley DC. The antigenic identity of peptide-MHC complexes: a comparison of the conformations of five viral peptides presented by HLA-A2. *Cell* 75, 693-708 (1993). doi:10.1016/0092-8674(93)90490-H

## Enzyme rules

Each enzyme profile, a named cleavage rule such as `trypsin`, names the source its rule comes from. `zpx rules --list` lists the profiles, [Enzyme rules](Enzyme-Rules) explains them, and `zpx rules --explain NAME` prints the evidence for one. The sources are:

- **Expasy PeptideCutter**, the source of the `trypsin-with-exceptions` rule. Gasteiger E, et al. Protein identification and analysis tools on the ExPASy server. In: *The Proteomics Protocols Handbook*, Humana Press, 571-607 (2005). doi:10.1385/1-59259-890-0:571
- **Pyteomics**, whose `expasy_rules` and `psims_rules` tables are the source of several profiles, and whose `psims_rules` table gives the PSI-MS enzyme names.
- **OpenMS**, whose `Enzymes.xml` defines the enzymes of several profiles.
- **cleaver**, the Bioconductor package by Sebastian Gibb. Its cleavage rules are taken from PeptideCutter, and it implements them in R.

The catalog also names the Sage adapter, a peer whose trypsin rule is a variant of zpx's (Sage has no WKP or MRP positive branches, see [Enzyme rules](Enzyme-Rules)), and `project` for rules zpx defines itself.

## Decoys and error estimation

[Decoys](Decoys) describes the decoys zpx makes. The papers below are on target-decoy search and on DecoyPyrat's method.

- Elias JE, Gygi SP. Target-decoy search strategy for increased confidence in large-scale protein identifications by mass spectrometry. *Nature Methods* 4, 207-214 (2007). doi:10.1038/nmeth1019
- Wright JC, Choudhary JS. DecoyPyrat: fast non-redundant hybrid decoy sequence generation for large scale proteomics. *Journal of Proteomics & Bioinformatics* 9(6) (2016). doi:10.4172/jpb.1000404. The DecoyPyrat README gives the title and journal, and links the paper in PubMed Central.

## Tools zpx is compared with

Sage, OpenMS, pyOpenMS, Pyteomics, seqkit, and DecoyPyrat are compared with zpx on whole proteomes, each under the zpx setting that matches its output, Sage with `trypsin-no-proline` and DecoyPyrat with `reverse-switch --cut-after KR` ([Comparing with other tools](Comparing-with-Other-Tools)). The reports name the differences that remain for the tools they time, with their causes, such as `mass-constants` on peptidoform masses for pyOpenMS and Pyteomics. AlphaBase, RPG, and Crux were timed only in the screening, on 10 MiB of Swiss-Prot, and left out of the timed comparison because their time and memory passed those of the slowest tools kept. cleaver is checked rule by rule against its R sources by `validation/rules.sh`, described on [For contributors](For-Contributors); that check needs Rscript, and cleaver is not timed.

| Tool        | Version       | Used for                                    |
| ----------- | ------------- | ------------------------------------------- |
| Sage        | 0.15.0-beta.2 | digestion, the search space                 |
| OpenMS      | 3.6.0         | digestion, decoys, database facts           |
| pyOpenMS    | 3.6.0         | digestion, decoys, peptidoforms and masses  |
| Pyteomics   | 5.0.2         | digestion, decoys, database facts, rules    |
| AlphaBase   | 1.10.2        | digestion, screened                         |
| RPG         | 2.0.5         | digestion, screened                         |
| Crux        | 4.3.2         | search space, screened                      |
| seqkit      | 2.14.0        | database facts                              |
| DecoyPyrat  | 1.0.1         | reverse-switch decoys                       |
| cleaver     | 1.50.0        | enzyme rules                                |

- Digestion is [Digestion](Digestion); decoys are [Decoys](Decoys), and `reverse-switch` is DecoyPyrat's method there.
- Database facts are [Checking a database](Checking-a-Database); the search space is [The search space](Search-Space); peptidoforms and masses are [Modifications and masses](Modifications-and-Masses); rules are [Enzyme rules](Enzyme-Rules).
- Screened means a candidate run on a small Swiss-Prot input (10 MiB in the digestion suite) before the timed comparison, which keeps only the tools close enough to be worth timing on large inputs.

- Lazear MR. Sage: an open-source tool for fast proteomics searching and quantification at scale. *Journal of Proteome Research* 22, 3652-3659 (2023). doi:10.1021/acs.jproteome.3c00486. Sage's README asks for this paper.
- Röst HL, et al. OpenMS: a flexible open-source software platform for mass spectrometry data analysis. *Nature Methods* 13, 741-748 (2016). doi:10.1038/nmeth.3959
- Röst HL, Schmitt U, Aebersold R, Malmström L. pyOpenMS: a Python-based interface to the OpenMS mass-spectrometry algorithm library. *Proteomics* 14, 74-77 (2014). doi:10.1002/pmic.201300246
- Goloborodko AA, et al. Pyteomics: a Python framework for exploratory data analysis and rapid software prototyping in proteomics. *Journal of the American Society for Mass Spectrometry* 24, 301-304 (2013). doi:10.1007/s13361-012-0516-6
- Levitsky LI, et al. Pyteomics 4.0: five years of development of a Python proteomics framework. *Journal of Proteome Research* 18, 709-714 (2019). doi:10.1021/acs.jproteome.8b00717
- McIlwain S, et al. Crux: rapid open source protein tandem mass spectrometry analysis. *Journal of Proteome Research* 13, 4488-4491 (2014). doi:10.1021/pr500741y
- Shen W, Le S, Li Y, Hu F. SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. *PLoS ONE* 11, e0163962 (2016). doi:10.1371/journal.pone.0163962
- Maillet N. Rapid Peptides Generator: fast and efficient in silico protein digestion. *NAR Genomics and Bioinformatics* 2, lqz004 (2020). doi:10.1093/nargab/lqz004

## How the comparisons are made

`tools/install.sh all` builds the peers at the versions above. It builds Sage and OpenMS, unpacks the Crux and seqkit releases, writes a wrapper for DecoyPyrat, and sets up the Python packages. OpenMS's dependencies are Fedora 44 packages unless `OPENMS_PREFIX` names another set, and cleaver's check needs Rscript. cleaver is neither built nor installed; `tools/adapters/r/cleaver.R` reads its R sources. The benchmark suites use these peers and do not install them. Each suite compares a tool's output with zpx's and times the tool only where its output passes the check. The results are on [Performance](Performance). The four suites, digestion, decoys, checks, and search space, report in `bench/digest/README.md`, `bench/decoy/README.md`, `bench/check/README.md`, and `bench/space/README.md`; `bench/README.md` lists the commands under Reproduce.
