# BoltzScan PWM reference sources

The 2026-12-01 runtime reference contains 19,442 scan-ready matrices, including
15,757 linked to a DNA-binding-domain (DBD) index, and 86 Pfam profiles. It
normalizes new matrices for MEME scanning, reconciles motif accessions and
protein identifiers, assigns DBD coordinates, and clusters eligible motifs.
The catalog and audit files record these changes and their input records.

| Source | Data used | Attribution and terms |
| --- | --- | --- |
| [CIS-BP 3.10](https://cisbp.ccbr.utoronto.ca/bulk.php) | Public motif exports and TF associations | [Weirauch et al.](https://doi.org/10.1016/j.cell.2014.08.009) and [Lambert et al.](https://doi.org/10.1038/s41588-019-0411-1). [CIS-BP's FAQ](https://cisbp.ccbr.utoronto.ca/faq.html) distinguishes the public matrices from licensed matrices identified in the metadata. Consult the original source for individual entries. |
| [JASPAR 2026](https://jaspar2026.elixir.no/) | Core matrices and TF associations | JASPAR consortium, [CC BY 4.0](https://jaspar.elixir.no/privacy-policy/). |
| [HOCOMOCO v14](https://hocomoco14.autosome.org/downloads_v14) | Human and mouse matrices | [Vorontsov et al.](https://doi.org/10.1093/nar/gkad1077), WTFPL with CC BY reuse expressly permitted by the source. |
| [Codebook](https://doi.org/10.1038/s41586-026-10798-9) | Supplementary Data 1 and Table 10 | Jolma, Laverty, Fathi et al. See the publisher's CC BY 4.0 notice and individual third-party attributions. |
| [Huo maize](https://doi.org/10.5281/zenodo.16027369) | Maize ampDAP-seq matrices and TF cross-references | Huo et al. The Zenodo matrix deposit is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). |
| [Galli maize](https://doi.org/10.5281/zenodo.14991916) | B73 and Mo17 DAP-seq matrices | Galli, Huang and Gallavotti, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). |
| [TransAt v1.0](https://doi.org/10.5281/zenodo.20556976) | Arabidopsis TF binding atlas matrices | Jegou, Lucas and Blanc-Mathieu, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). |
| [footprintDB](https://footprintdb.eead.csic.es/download/) | EEADannot plant matrices and curated protein links | EEAD-CSIC, [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). |
| [SoyTFtarget](https://cbi.njau.edu.cn/SoyTFtarget/download.php) | DAP-seq matrices from the public merged MEME file | [Zhang et al.](https://doi.org/10.1093/plphys/kiaf318). The matrix download page gives no separate license. |

The footprintDB-derived data are provided for noncommercial use under CC
BY-NC-SA 4.0. Retain the attribution and apply the same license to shared
adaptations of those data. Reuse of other upstream components follows their
respective terms.

The sequence index uses records from [UniProt](https://www.uniprot.org/)
([CC BY 4.0](https://sparql.uniprot.org/.well-known/void)),
[TAIR](https://www.arabidopsis.org/), [MaizeGDB B73 v4](https://download.maizegdb.org/Zm-B73-REFERENCE-GRAMENE-4.0/),
and [SoyBase Wm82.a2.v1](https://data.soybase.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/).
The compact HMM subset comes from [Pfam](https://ftp.ebi.ac.uk/pub/databases/Pfam/)
under CC0. See `pfam/plant_tf_pfam_manifest.json` for the exact source checksum
and accessions.
