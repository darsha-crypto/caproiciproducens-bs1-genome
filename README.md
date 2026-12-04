# Complete genome, transcriptome reads and pangenome of *Caproiciproducens galactitolivorans* BS-1<sup>T</sup>

Code, intermediate tables and figures for the Scientific Data Data Descriptor

> Prabhaharan, D., Sasidharan Nair, P., Kim, H., Jeon, B. S. & Sang, B.-I. Complete genome, transcriptome reads
> and pangenome of the caproate-producing bacterium *Caproiciproducens galactitolivorans* BS-1<sup>T</sup>.
> *Scientific Data* (submitted, 2026).

*C. galactitolivorans* BS-1<sup>T</sup> (= JCM 30532<sup>T</sup> = KCCM 43048<sup>T</sup>) is a strictly anaerobic
chain-elongating bacterium that produces caproate from galactitol and sugars. Its genome was sequenced on a PacBio
RS II and assembled with HGAP (Celera Assembler) into a circular chromosome and a plasmid; RNA-seq reads of a
glucose-grown culture were sequenced on an Illumina NovaSeq 6000.

## Data

| Data | Where |
|---|---|
| PacBio RS II subreads | NCBI SRA, study SRP215985 (run SRR29924402), BioProject PRJNA552460, BioSample SAMN12207106 |
| RNA-seq reads | NCBI SRA run SRR30211626 (BioSample SAMN43088361; 15,539,359 read pairs, 2 × 101 bp) |
| Genome assembly | GenBank GCA_008807115.1 (chromosome CP041369.1, plasmid CP041368.1) |
| Annotations, domains, DRAM, QC reports, pangenome tables, ANI, gene table, species tree | Figshare, https://doi.org/10.6084/m9.figshare.35166097 |
| KBase Narratives | workspace 187207 (SRA reads, Prokka and RASTtk genomes, domains, 18 chain-elongator genomes, species tree, ANI, pangenome, Flye re-assembly) and 191240 ("PG_CG"; RNA-seq reads) |

## Genome at a glance

| | BS-1<sup>T</sup> |
|---|---|
| Assembly | chromosome 2,600,032 bp (GC 48.1%) + plasmid 22,880 bp (GC 48.0%) |
| Raw subreads (SRR29924402) | 175,595 subreads, 1,279,271,070 bases (~488×), mean quality Phred 9.07 |
| CheckM v1.0.18 (o__Clostridiales, 263 markers) | 98.66% complete, 1.34% contamination |
| BUSCO v5.8.3, genome mode (clostridia_odb10, 247 markers) | C 99.2% (S 98.0%, D 1.2%), F 0.0%, M 0.8% |
| BUSCO v5.8.3, genome mode (bacteria_odb10, 124 markers) | C 95.2% (S 90.3%, D 4.8%), F 1.6%, M 3.2% |
| GTDB-Tk v2.3.2 (r214) | s__*Caproiciproducens galactitolivorans* (f__Acutalibacteraceae), ANI 100.0% (AF 0.998) to GCF_004768785.1 |
| Prokka | 2,591 genes, 2,516 CDS |
| RASTtk (re-run 2026, `187207/578/1`) | 2,731 protein-coding genes, 131 non-coding features |

## Technical validation

* Read mapping (`scripts/11_map_reads_depth.py`, minimap2/mappy map-pb): 94.4% of SRR29924402 subreads (97.8% of bases)
  map; chromosome ~338×, plasmid ~119×; depth highest near *dnaA* (replication origin) — Fig. 8a–c (`scripts/10_draw_read_depth.py`).
* BUSCO v5.8.3 (genome mode, Prodigal, odb10 datasets of 2024-01-08) on GCA_008807115.1: results in `results/BUSCO/`, Fig. 8d.
* Flye v2.9 re-assembly of the SRA subreads (Filtlong-filtered) agrees with GenBank at 99.99% (`results/assembly_comparison/`).
* The independent short-read draft of the same strain (JCM 30532, GCF_004768785.1) differs by 8 SNPs and 7 small indels over
  97.8% of the chromosome; the draft lacks the rRNA operons, IS256 copies and the plasmid (`scripts/12_compare_assemblies.py`).

## Pangenome of the genus *Caproiciproducens* (10 genomes)

OrthoMCL (KBase, `187207/613/1`) on RASTtk annotations of the 10 genomes in `data/genomes.tsv` (all cultured
*Caproiciproducens* strains in GenBank + *Caproicibacter fermentans* 7D4C2):
33,254 genes in **10,685 gene families** — 1,180 core, 3,416 accessory and 6,089 genome-specific; Heaps' law γ = 0.53.
BS-1<sup>T</sup>: 2,731 genes, 2,424 in 2,323 homolog families, 307 singletons, 322 genome-specific families.
ANI (`results/ani/`): BS-1<sup>T</sup> vs the hot-spring isolate GCF_029266045.1 99.66%; the genome deposited as
*C. galactitolivorans* YR-4 (GCF_026672255.1) is only 84.4% and is treated as *Caproiciproducens* sp.

## Chain-elongation genes in 18 caproate-producing genomes

`data/chain_elongators.tsv` (= Supplementary Table 1) lists the 10 pangenome genomes plus *Clostridium kluyveri*,
*Megasphaera hexanoica*, *M. elsdenii*, *Eubacterium pyruvativorans* and other chain elongators. RASTtk functions
(`data/chain_elongation/`) were searched with the patterns in `data/chain_elongation_roles.tsv`
(`scripts/13_count_chain_elongation_genes.py` → `results/chain_elongation/`; Fig. 6). The complete galactitol set
(gatABCD + kbaY) occurs only in the two *C. galactitolivorans* genomes; Ech and the bifurcating hydrogenase HydABC
occur in all *Caproiciproducens* except NJN-50. Species tree of the 18 genomes: Fig. 2a (`187207/584/1`).

BS-1<sup>T</sup> loci: galactitol PTS + tagatose-6-P pathway (chromosome 188.8–195.9 kb), reverse β-oxidation cluster
thl–crt–hbd–bcd–etfBA (Prokka IANIJNND_00482–00487), acyl-CoA:acetate CoA-transferase YdiF (IANIJNND_00489, Prokka only),
Rnf (rnfCDGEAB), Ech and hydABC.

## Repository layout

```
data/            genome lists, KBase exports (pangenome, COG hits, species tree, RASTtk functions), FastQC data (PacBio, RNA R1/R2), DRAM product
docs/kbase_workflow.md
scripts/
  01_build_pangenome_tables.py     pangenome tables (Table 3)
  02_make_pangenome_figures.py     Fig. 4 (rings) and Fig. 5 (accumulation + COG categories)
  (ANI matrix is written by 04_draw_species_tree.py from the KBase FastANI pairs)
  04_draw_species_tree.py          Fig. 2 (18-genome tree + ANI heatmap)
  05_draw_genome_map.py            Fig. 1 (chromosome + plasmid)
  06_draw_dram_summary.py          Fig. 3
  07_draw_chain_elongation_genes.py  Fig. 6
  09_draw_read_qc.py               Fig. 7 (PacBio + RNA-seq FastQC)
  10_draw_read_depth.py            Fig. 8 (read depth; BUSCO panel with busco=...)
  11_map_reads_depth.py            SRA read mapping (minimap2/mappy)
  12_compare_assemblies.py         GenBank vs Flye and vs JCM 30532 draft
  13_count_chain_elongation_genes.py  chain-elongation gene table (Fig. 6)
results/  pangenome/, figures/ (OptionA_circular = Fig. 4, FigS_read_QC = Fig. 7), ani/, chain_elongation/,
          read_mapping/, assembly_comparison/, BUSCO/, Supplementary_Table_1_genomes.xlsx
```

## Licence

MIT (code). The data are released under CC BY 4.0 with the Figshare record.
