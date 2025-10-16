# Systematic Genome Mining of Peptide Metallophore in Streptomyces

## 1. Data collection

- [519 *Streptomyces* reference genomes collected from NCBI](data/genome_metadata.tsv)



## 2. BGC prediction 

predict BGCs in genome using antiSMASH (v7.0.1)

```bash
# run antismash
antismash --genefinding-tool prodigal -c 36 --cb-knownclusters --clusterhmmer --tigrfam --cc-mibig --pfam2go --rre --tfbs --smcog-trees genome.fna.gz

# extract BGC abundance table
python3 ex_antismash_bgc.py antismash_results antismash_results.xlsx
```

- [extracted BGC abundance table](data/antismash_results.xlsx)



extract NRP-metallophore BGC for further analysis

```
No. Genome: 519(references)
No. BGCs(region): 18848
No. NRP-metallophore BGCs(region): 352
No. NRP-metallophore BGCs(protocluster): 357 (5 BGC regions contain 2 protoclusters)
```

- [all BGC regions information table](data/region_info.tsv)





## 3. BGC clustering

construct BGC network using BiG-SCAPE (v2.0.0b8)

```bash
bigscape cluster -c 24 --pfam-path Pfam-A.hmm -i antiSMASH_results_folder -o bigscape_res --alignment-mode glocal -m 4.0 --mix --include-singletons --gcf-cutoffs=0.3 --include-classes "NRP-metallophore" --classify "class" --record-type "protocluster"
```



extract proto-core protein sequences and build phylogenetic tree via MAFFT (v7.505) and FastTree (v2.1.11)

```bash
# extract proto-core
python3 ex_proto_core_from_gbk.py

# Multiple sequence alignment and tree building
# 
mafft --auto --thread 36 proto_core_pep_sequences.fasta > proto_core_pep_aligned.fasta
FastTree proto_core_pep_aligned.fasta > proto_core_pep_tree.nwk
```

- [extracted photo-core protein sequences](data/proto_core_pep_sequences.fasta)

- [fasttree output nwk file](data/proto_core_pep_tree.nwk)



## 4. Homologic BGC search

find BGC with homology to the proto-core region of the *ser* BGC using cblaster (v1.3.20)

```bash
find NRP-metallophore_BGC_GBK/ -name "*.gbk" > db.txt
cblaster makedb db.txt -n db
cblaster search -m local -db db.dmnd -qf scaffold522quiver.region002.gbk --session_file session.json --plot my_plot.html --output summary.csv --output_decimals 2 --binary abspres.csv --binary_delimiter "," 
```



