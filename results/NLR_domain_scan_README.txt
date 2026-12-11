NLR domain scan (done by Claude, AI)
- Proteins: NCBI RefSeq GCF_036512215.1 (SLM_r2.1) protein.faa; NP_ proteins = those encoded by the NM_ transcripts quantified by Salmon.
- Step 1: all tomato proteins searched with Pfam NB-ARC (PF00931), E < 1e-5 -> 175 genes genome-wide, 12 with NP_ proteins (all 12 in the DESeq2 table).
- Step 2: those 12 NP_ proteins scanned (pyhmmer 0.12.3, hmmscan, E <= 1e-2) with Pfam HMMs from InterPro:
  NB-ARC PF00931, Rx_N (CC) PF18052, WHD_DRP PF23559, TIR PF01582, TIR_2 PF13676, RPW8 PF05659,
  LRR_1 PF00560, LRR_8 PF13855, LRR_14 PF23598, LRR_3 PF07725, LRR_4 PF12799.
- NLR = NB-ARC + at least one LRR domain. Mi-1G (NP_001333108.1, 996 aa) has CC + NB-ARC but no LRR was found.
