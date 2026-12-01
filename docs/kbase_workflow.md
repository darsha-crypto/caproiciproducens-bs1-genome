# KBase workflow — *Caproiciproducens galactitolivorans* BS-1<sup>T</sup>

Object references are `workspace/object/version`. Workspace 187207 holds the SRA subreads, the Prokka and RASTtk
genomes, the domain annotations, the 18 chain-elongator genomes, the species tree, the ANI, the pangenome and the Flye
re-assembly; workspace 191240 (Narrative "PG_CG", owner psn43) holds the RNA-seq reads (the earlier 18-Clostridia
pangenome `191240/167` is superseded). App versions are those of the KBase catalogue on 30 November 2026.

| Step | KBase app (module, commit) | Key parameters | Input → output object |
|---|---|---|---|
| Genome assembly (2019, outside KBase) | HGAP + Celera Assembler v1, SMRT Portal v2.3, Quiver v1 | genome size 5 Mb, 30× target coverage, overlap error 0.06, min. overlap 40, k-mer 14 | GCA_008807115.1 (CP041369.1, CP041368.1) |
| Import subreads | Import SRA File as Reads From Web, kb_uploadmethods (`5b93464`) | SRR29924402 | `187207/413/1` (175,595 subreads) |
| RNA-seq reads | Import SRA / paired-end reads | SRR30211626 | `191240/3/1` (`CG_Ar`, 15,539,359 pairs) |
| Read quality | FastQC v0.12.1, kb_fastqc (`7e67f70`) | — | PacBio and RNA R1/R2 reports (data in `data/read_qc/`) |
| Completeness | CheckM v1.0.18, kb_Msuite (`fae9ff5`) | lineage workflow | report `187207/417`: 98.66% complete, 1.34% contamination (o__Clostridiales, 263 markers) |
| Taxonomy | GTDB-Tk v2.3.2, kb_gtdbtk (`99839a0`) | GTDB r214 | s__C. galactitolivorans, ANI 100.0% (AF 0.998) to GCF_004768785.1 |
| Annotation (1) | Prokka v1.14.5, ProkkaAnnotation (`1967e07`) | kingdom Bacteria | `187207/410/1` (2,591 genes, 2,516 CDS) |
| Annotation (2) | Import GenBank File (GenomeFileUtil `c8c6948`) + Annotate Genomes with RASTtk (RAST_SDK `7171090`) | GCA_008807115.1 | `187207/578/1` (2,731 CDS, 131 non-coding features) |
| Protein domains | Annotate Domains in a Genome, DomainAnnotation (`093b943e`) | `All-1.0.10`, `TIGRFAMs-15.0-only`, `NCBI-PGAP-8.0-only` | RASTtk genome `187207/578/1`: All `187207/611/1` (COG 1,847 genes; Pfam 2,072), TIGRFAMs `187207/607/1` (822 genes, 684 models), PGAP `187207/609/1` (939 genes, 792 models) — Table 2 |
| Reference genomes | Import GenBank File (ftp) + RASTtk | 9 pangenome genomes (`data/genomes.tsv`) + 8 further chain elongators (`data/chain_elongators.tsv`) | `187207/497–555` (refs in the tables) |
| Pangenome | Compute Pangenome with OrthoMCL, PangenomeOrthomcl (`ec78927c`) | default; 10 genomes | `187207/613/1` (10,685 families, 33,254 genes) |
| Species tree | Insert Set of Genomes Into SpeciesTree v2.2.0, SpeciesTreeBuilder (`dce166f`) | 18 genomes, 49 core COG families, FastTree2 | `187207/584/1`, exported to `data/kbase_reports/SpeciesTree_CE_kbase.json` |
| ANI | Compute ANI with FastANI (`5dc3c04`) | 10 pangenome genomes | report `187207/503` (`results/ani/`) |
| Re-assembly | Filtlong (kb_filtlong `16ccf36`) + Flye v2.9 (kb_flye `c0ab39e`) | min. length 1,000 bp, keep 90%, target 500 Mb; pacbio-raw | `results/assembly_comparison/` |
| HMMER screens | kb_hmmer (`6c33879`): HMMER_dbCAN_Search, HMMER_MT_Bioelement_Search, HMMER_PhyloMarkers_Search | dbCAN e-value 1e-15; others e-value 1e-3, bit score 100, model coverage 35%; bacterial PhyloMarkers | RASTtk genome `187207/578/1`; reports `187207/615–617` (Figshare CG_04) |
| DRAM | Annotate and Distill Genomes with DRAM | RASTtk genome | product / annotations in `data/annotation/` |

RNA-seq processing (fastp, STAR, Salmon, edgeR TMM/CPM) was done outside KBase; versions to be added by P. Sasidharan Nair.
The genome-scale metabolic model of the earlier draft is not part of the Data Descriptor.
