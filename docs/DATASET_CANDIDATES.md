# Dataset candidates — temporal, real, small

Verified on 2026-12-14 against the criteria in `HANDOFF.md`, before any
large download. Nothing here has been downloaded yet.

Criteria, all mandatory: at least 20 timepoints in the same host or
station, dated metadata with a legible event or perturbation window,
confirmed open accession with a verified reuse licence, and a size that
fits a public demonstration. Shotgun metagenomic data are preferred,
because gene-family functions are then observed rather than predicted.

## Candidates checked

| Candidate | Data type | Timepoints per host or station | Perturbation or event | Accession and licence | Size for a demo |
| --- | --- | --- | --- | --- | --- |
| Caporaso et al. 2011, "Moving pictures of the human microbiome" | 16S V4 (plus a V2 subset) | Daily sampling for 15 months (one subject) and 6 months (the other); gut samples subsampled to 130 observations per subject and body site in the paper's analysis | Partial: no marked event window in the paper; food, medication and travel are discussed only as possible extrinsic factors | MG-RAST 4457768.3–4459735.3 as stated in the paper; ENA ERP021896 in Earth Microbiome Project listings. Article licence CC BY 2.0 verified; repository reuse terms to re-confirm at download | Not verified this pass for a processed table. Raw reads cover about 1,422 plus 531 samples across all body sites, so reads should not be the demo path |
| David et al. 2014, "Diet rapidly and reproducibly alters the human gut microbiome" | 16S and ITS reads, plus metatranscriptomic RNA-seq on a subset | Two diet arms per subject (4 days baseline, 5 days diet, 6 days washout each); 235 16S samples across 11 recruited subjects, 9 completing both arms | Strong: two 5-day plant-based and animal-based diet arms with dye-marked start and end | GEO GSE46761 for RNA-seq; MG-RAST project 6248 for 16S and ITS reads. No reuse licence verified: the fetched manuscript is under journal terms, not a Creative Commons licence | Not verified this pass. RNA-seq is only 3 baseline days plus the final 2 days of each diet, so measured expression is sparse per host even though 16S is daily |
| Blanes Bay and Banyuls gene catalogues, Zenodo record 17183573 | Shotgun metagenomes, processed gene-family counts (KEGG, COG, CAZy, pfam) | Monthly metagenomes, January 2009 to December 2015: 84 samples at Blanes Bay (BBMO) and 90 at Banyuls (SOLA), 174 in total | Partial: no single marked perturbation; seasonal and environmental windows must be marked from the environmental metadata that ships with the record | Zenodo DOI 10.5281/zenodo.17183573, CC BY-SA 4.0, open record. Source metagenomes in ENA under PRJEB48035 and PRJEB51979 | Scoped download fits: KEGG counts table 14,340,709 bytes, COG 8,840,628 bytes, CAZy 779,949 bytes, pfam 27,561,018 bytes, environmental metadata 17,605 bytes. Excluded: gene taxonomy 5.9 GB and reference FASTA files of 32 GB and 40 GB |

## Checked and set aside

Faith et al. 2013 followed 37 adults for up to 5 years, but with only
2 to 13 samples per person, so it does not meet the 20-timepoints-per-host
criterion. The 2013–2016 Blanes Bay 16S ASV table on Zenodo
(10.5281/zenodo.16866531) is set aside for this demo because the record
is restricted and CC BY-NC, even though the underlying ENA project
PRJEB48035 is open.

## Verdict

No candidate is perfect on the perturbation criterion. David et al.
2014 has the clearest perturbation, but it fails today's licence gate
and its measured-expression subset is sparse. Caporaso et al. 2011 is
the strongest human-gut series, but it is 16S only, so any pathway
result would have to be labelled as predicted, and it has no marked
event window in the paper. The Blanes Bay gene catalogue meets the
timepoints, metadata, licence and scoped-size gates and gives observed
shotgun functions, at the cost of seasonal windows instead of a single
marked perturbation.

Recommendation, pending a short confirmation from the user before any
download: start with the Blanes Bay catalogue, scoped to the KEGG (or
COG) counts table plus the environmental metadata, filtered to the
Blanes Bay samples. If a human-gut narrative matters more than
observed functions, the fallback is Caporaso et al. 2011 through a
processed table, with functions labelled as predicted only.

## Sources

- Caporaso et al. 2011, Genome Biology, PMC3271711:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3271711/
- David et al. 2014, Nature, PMC3957428:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3957428/
- Gene catalogues record, Zenodo 17183573:
  https://zenodo.org/records/17183573
- Blanes Bay 16S ASV table record, Zenodo 16866531:
  https://zenodo.org/records/16866531
- Faith et al. 2013, PubMed 23828941:
  https://pubmed.ncbi.nlm.nih.gov/23828941/
