# GSE242769 documentation

## Dataset accession and source

GSE242769 is a public NCBI Gene Expression Omnibus (GEO) series:

- GEO series: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242769>
- Vehicle sample: GSM7770305 (SRA experiment SRX21706237)
- Gal-3 exposure sample: GSM7770306 (SRA experiment SRX21706238)

The deposited material is mouse spinal dorsal-horn single-nucleus RNA-seq data. The local audit identified GEXSCOPE/CeleScope v1.14.0 processing and the GRCm38/mm10 reference in the deposited sample metadata.

## Experimental design

The planned comparison was a descriptive module-score assessment of spinal Gal-3 exposure versus vehicle after six days of treatment. The official GEO series design states that each condition comprised one sample containing spinal dorsal horn from three male mice.

## Sample and library structure

The two conditions are represented by one deposited expression library each. Each pooled library was prepared from three male mice. Thus, the three mice contributed to the preparation of one pooled library; they are not three independent expression-level biological replicates.

The statistical observation unit is therefore one pooled library per condition (`n = 1` per condition). No cell nucleus, barcode, or mouse within a pooled library was treated as an independent biological replicate.

## Biological replication and statistical limitations

With one pooled library in each condition, this dataset cannot support reliable between-condition inferential statistics, biological-replicate confidence intervals, or a formal test of module-score differences. No P values, FDR values, or biological-replicate confidence intervals are reported for this comparison in the corrected dataset handling. This documentation update did not perform a new analysis.

## Incomplete vehicle expression matrix

The vehicle expression matrix for GSM7770305 in the deposited archive copy available locally for this study was incomplete. The local archive audit found a declared Matrix Market dimension of 53,715 genes by 18,359 barcodes with 30,306,272 non-zero records, but only 7,778,127 complete coordinate records (25.665074%) were readable. The matrix member was short by 296,805,355 bytes and ended with an incomplete record fragment. The Gal-3 exposure matrix was structurally complete in the local audit, but a complete treatment matrix cannot recover a valid two-condition comparison when the vehicle matrix is incomplete. These integrity findings concern the local archive copies available for the study; the current remote expression archives were not re-downloaded in this documentation audit. This local finding does not establish that the files currently hosted by GEO are incomplete or damaged. Researchers should independently check any newly retrieved copy.

## Why reliable module-level directional assessment was not possible

The missing vehicle values prevent a reliable determination of whether any of the seven predefined module scores increased, decreased, or remained unchanged after Gal-3 exposure. The analysis does not infer a direction from the Gal-3-only library, from expected biology, or from another perturbation dataset. In particular, the incomplete vehicle matrix must not be treated as zero or as evidence of no effect.

## Why GSE242769 was excluded from module-level inference

GSE242769 was retained in the dataset screening inventory for descriptive consideration, but was not included in module-level inference because the vehicle expression matrix in the deposited archive copy available locally for this study was incomplete and only one pooled library was available per condition. No valid historical seven-module result could be recovered from the local audit. The seven modules were therefore recorded as **not assessable** for this dataset, without changing their definitions or gene membership.

## Handling in the manuscript

The corrected manuscript handling supplied by the author retains this dataset as a screening and descriptive-evaluation resource only. It is not used as formal quantitative evidence in the cross-dataset module synthesis. This documentation follows that handling; it does not certify an independently identified submitted manuscript file. Manuscript wording should distinguish three mice used to make each pooled library from one independent library (`n = 1`) per condition and should avoid claiming Gal-3 directionality, no effect, or a completed statistical validation from GSE242769.

## Reproducibility and data access

This repository distributes code and documentation only. It does not distribute GEO expression matrices, raw sequencing data, processed objects, result tables, figures, or other research data. Users should obtain the public series and sample records directly from GEO and verify the deposited files before attempting any descriptive processing.

The v1.0.0 release included an unused GSE242769 projection helper defining five historical GRN modules, rather than the seven predefined modules. It did not execute a comparison, and no retained analysis script depended on it. That helper is excluded from the current repository contents; the existing v1.0.0 release and Git history remain intact. No replacement analysis or synthetic expression values were created. Figure 2/S2 code analyses GSE211119, while the Figure 6 synthesis uses GSE307127, GSE316055 and GSE213157. Neither workflow uses a GSE242769 projection.

The v1.0.0 Zenodo archive does **not** contain this documentation update. The v1.0.1 version identifier is `10.5281/zenodo.24771136`, associated with Zenodo record 24771136 under Concept DOI `10.5281/zenodo.23917465`. Consult the v1.0.1 record for its publication status and downloadable archive. The earlier v1.0.0 archive remains unchanged.

## References and source URLs

- NCBI GEO series GSE242769: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242769>
- Official GEO SOFT metadata, including the pooled-sample design: <https://ftp.ncbi.nlm.nih.gov/geo/series/GSE242nnn/GSE242769/soft/GSE242769_family.soft.gz>
- NCBI GEO sample GSM7770305: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7770305>
- NCBI GEO sample GSM7770306: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7770306>
- Public repository: <https://github.com/zhangcong619/gal3-myeloid-transcriptional-programs>
- Version identifier (v1.0.1): <https://doi.org/10.5281/zenodo.24771136>
- Versioned Zenodo archive (v1.0.0): <https://doi.org/10.5281/zenodo.23917466>
- Zenodo Concept DOI (all versions): <https://doi.org/10.5281/zenodo.23917465>
